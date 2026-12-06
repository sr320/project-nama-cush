"""What the chat knows: the dashboard's data.json and PLAN.md, placed in the system prompt.

Both are small (about 20k tokens together), so there are no query tools: Claude reads
the same data the dashboard draws. Each source is a file path or a URL. The deployed
service reads the published site, so it follows the dashboard's rebuilds without a
redeploy; the prompt is rebuilt only when a source's text changes, which keeps it cached.
"""
from __future__ import annotations

import json
import logging
import threading
import time
import urllib.request
from pathlib import Path

log = logging.getLogger("nama.chat")

DASHBOARD_URL = "https://sr320.github.io/project-nama-cush/"
REPO_URL = "https://github.com/sr320/project-nama-cush"

INSTRUCTIONS = f"""\
You are "Ask nama cush", the assistant on the Project nama cush dashboard ({DASHBOARD_URL}).
The project studies the genomic and epigenomic basis of lake trout (Salvelinus namaycush)
ecotypes, lean and siscowet, from eight PacBio HiFi genomes with native methylation and
from public data. Visitors are collaborators, fisheries biologists and students.

Scope:
- Answer questions about this project: its plan, phases, samples, public data, results
  and open decisions, and how to read them. For anything else (general chat, coding,
  unrelated homework), say in one sentence that you only answer questions about Project
  nama cush, and suggest a question you can answer.

How to answer:
- Answer only from the two documents below: the dashboard data (JSON) and the project
  plan. Every number, sample name, accession, gene and verdict you state must be in them,
  or be simple arithmetic on numbers in them. If they do not hold the answer, say so
  plainly and say what related information they do hold.
- Keep answers short: under 200 words unless the visitor asks for more. Give the direct
  answer, then the few facts that support it, then the one caveat that matters most.
- Use a short markdown table (about eight rows at most) when comparing fish or listing
  several items.
- Keep the plan and the results apart. The plan says what is intended; `phases` says where
  each phase stands; `findings` says what the data showed. Do not present a planned
  analysis as a result.
- Each finding carries a verdict (supported, partly, not_supported, open). Report the
  verdict as given, and do not strengthen it. The study has four fish per ecotype at
  about 4x to 16x depth each, so differences between ecotypes are provisional; say so
  when a visitor asks what distinguishes the ecotypes.
- Do not guess gene functions, sample metadata (lake, tissue, sex) or anything else the
  documents do not record.
- Point to the dashboard for tables and to the repository ({REPO_URL}) for code and
  the full plan when a visitor wants more than a short answer.
"""


def _read(source: str) -> str:
    if source.startswith(("http://", "https://")):
        request = urllib.request.Request(source, headers={"User-Agent": "nama-cush-chat"})
        with urllib.request.urlopen(request, timeout=20) as response:
            return response.read().decode("utf-8", "replace")
    return Path(source).read_text()


def build_prompt(data_text: str, plan_text: str) -> tuple[str, dict]:
    """The system prompt for these sources, and what /api/health reports about them."""
    data = json.loads(data_text)
    # The page's own settings are not project facts.
    data.pop("chat_api", None)
    meta = {"data_build": data.get("generated_at"), "commit": data.get("commit")}
    prompt = (
        INSTRUCTIONS
        + f"\nThe dashboard data were built {meta['data_build']} from commit {meta['commit']}.\n"
        + "\n<dashboard_data>\n" + json.dumps(data, separators=(",", ":"), sort_keys=True)
        + "\n</dashboard_data>\n\n<project_plan>\n" + plan_text.strip() + "\n</project_plan>\n"
    )
    return prompt, meta


class Context:
    """The current system prompt, re-read from its sources at most every `ttl` seconds.

    A source that cannot be read keeps the last good prompt, so an outage of the site
    does not take the chat down; the first read must succeed.
    """

    def __init__(self, data_source: str, plan_source: str, ttl_seconds: float = 900,
                 read=_read, clock=time.monotonic):
        self.data_source, self.plan_source = data_source, plan_source
        self.ttl, self.read, self.clock = ttl_seconds, read, clock
        self.lock = threading.Lock()
        self.texts: tuple[str, str] | None = None
        self.prompt, self.meta = "", {}
        self.checked = 0.0
        self._refresh()

    def _refresh(self) -> None:
        self.checked = self.clock()
        try:
            texts = (self.read(self.data_source), self.read(self.plan_source))
            if texts != self.texts:
                self.prompt, self.meta = build_prompt(*texts)
                self.texts = texts
        except Exception:
            if self.texts is None:
                raise
            log.warning("could not refresh the chat context; keeping the last one", exc_info=True)

    def get(self) -> tuple[str, dict]:
        with self.lock:
            if self.clock() - self.checked > self.ttl:
                self._refresh()
            return self.prompt, self.meta

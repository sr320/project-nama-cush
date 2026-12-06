"""One chat turn: Claude answers a visitor's question from the dashboard data and plan.

`run_turn` streams events as they happen, for the server to relay to the browser:

* {"type": "text", "text": ...}           a fragment of Claude's answer
* {"type": "notice", "text": ...}         something the visitor should know (a cut-off answer)
* {"type": "error", "code", "message"}    the turn could not be answered
* {"type": "done", ...}                   the turn's usage and estimated cost

Conversations are held in memory for an hour; Claude's responses are appended to
the history unchanged, as the API requires for its thinking blocks.
"""
from __future__ import annotations

import threading
import time
import uuid
from collections.abc import Iterator
from dataclasses import dataclass, field

from chat.limits import cost_usd

FALLBACK_BETA = "server-side-fallback-2026-07-01"


@dataclass
class ChatConfig:
    model: str = "claude-opus-5-5"
    effort: str = "medium"
    # Per response. Answers are short; this leaves room for thinking.
    max_tokens: int = 16000
    max_turns: int = 10
    # Server-side refusal fallbacks (not available for Haiku models).
    fallbacks: bool = True


@dataclass
class Conversation:
    id: str
    messages: list = field(default_factory=list)
    turns: int = 0
    last_used: float = field(default_factory=time.monotonic)
    lock: threading.Lock = field(default_factory=threading.Lock)


class Conversations:
    """In-memory conversations, dropped an hour after their last turn."""

    def __init__(self, ttl_seconds: float = 3600, max_conversations: int = 2000, clock=time.monotonic):
        self.ttl, self.max, self.clock = ttl_seconds, max_conversations, clock
        self.items: dict[str, Conversation] = {}
        self.lock = threading.Lock()

    def get_or_create(self, conversation_id: str | None) -> Conversation:
        now = self.clock()
        with self.lock:
            for cid in [c for c, conv in self.items.items() if now - conv.last_used > self.ttl]:
                del self.items[cid]
            conv = self.items.get(conversation_id or "")
            if conv is None:
                if len(self.items) >= self.max:  # evict the least recently used
                    del self.items[min(self.items, key=lambda c: self.items[c].last_used)]
                conv = Conversation(id=uuid.uuid4().hex)
                self.items[conv.id] = conv
            conv.last_used = now
            return conv


def _request(config: ChatConfig, system: str, messages: list) -> dict:
    params = {
        "model": config.model,
        "max_tokens": config.max_tokens,
        # The system prompt holds all the project data and is the same for every
        # visitor, so it caches; the top-level marker caches the growing conversation.
        "system": [{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}],
        "messages": messages,
        "cache_control": {"type": "ephemeral"},
        "output_config": {"effort": config.effort},
    }
    if config.fallbacks:
        params["betas"] = [FALLBACK_BETA]
        params["fallbacks"] = "default"
    return params


def run_turn(client, conversation: Conversation, question: str, config: ChatConfig,
             system: str, spend=lambda usd: None) -> Iterator[dict]:
    """Answer one question, streaming events.

    `spend` receives the response's estimated cost as soon as it is known. On an
    exception, or when the caller stops reading, the conversation is rolled back to
    before the question, so a failed turn leaves no half-built history.
    """
    if conversation.turns >= config.max_turns:
        yield {"type": "error", "code": "conversation_limit",
               "message": f"This conversation has reached {config.max_turns} questions. Start a new one."}
        return

    start = len(conversation.messages)
    conversation.messages.append({"role": "user", "content": question})
    try:
        with client.beta.messages.stream(**_request(config, system, conversation.messages)) as stream:
            for event in stream:
                if event.type == "text":
                    yield {"type": "text", "text": event.text}
            response = stream.get_final_message()
        model = getattr(response, "model", None) or config.model
        cost = cost_usd(model, response.usage)
        spend(cost)
        if response.stop_reason == "refusal":
            del conversation.messages[start:]
            yield {"type": "error", "code": "refusal",
                   "message": "The assistant could not answer this question. Try rephrasing it."}
            return
        conversation.messages.append({"role": "assistant", "content": response.content})
        if response.stop_reason == "max_tokens":
            yield {"type": "notice", "text": "The answer was cut off. Ask for a shorter answer "
                                             "or a narrower question."}
    except BaseException:
        del conversation.messages[start:]
        raise

    conversation.turns += 1
    usage = {key: getattr(response.usage, key, 0) or 0 for key in
             ("input_tokens", "output_tokens", "cache_creation_input_tokens", "cache_read_input_tokens")}
    yield {"type": "done", "conversation_id": conversation.id, "model": model,
           "usage": usage, "cost_usd": round(cost, 6)}

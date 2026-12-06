# Ask nama cush chat service

The page [site/ask.html](../site/ask.html) lets a visitor ask about the project in plain language.
A static site cannot hold an API key, so the page talks to this small service, which holds the key
and calls Claude. It is modelled on [Ask AREE](https://sr320.github.io/AREE/ask_aree.html).

## How it answers

There are no query tools. The dashboard's `data.json` (phases, fish, public reads, findings and
their tables) and `PLAN.md` are about 20k tokens together, so both go in the system prompt
(`chat/context.py`), with rules to answer only from them, keep the plan apart from the results,
and report each finding's verdict as given. The deployed service reads both from the published
site and repository and checks for a new build every 15 minutes, so it follows the dashboard
without a redeploy. The prompt is cached, so a question costs about a cent after the first.

- `POST /api/chat` `{"message": ..., "conversation_id": ...}` returns server-sent events:
  `start`, `text`, `notice`, `error`, `done`.
- `GET /api/health` returns the model, the dashboard build in use, and whether questions are
  being accepted.

## Limits

Held in memory, for one instance: 10 questions per visitor per hour and 30 per day, 10 questions
per conversation, 1000 characters per question, and a daily spend cap (default $5) after which
the page says the chat has reached its limit. Only `https://sr320.github.io` may call it. Set a
monthly spend limit on the API key's workspace as the hard backstop.

Settings are `NAMA_CHAT_*` environment variables; see `Settings` in `chat/server.py`. The model
is `claude-opus-5-5` at medium effort (`NAMA_CHAT_MODEL`, `NAMA_CHAT_EFFORT`), with Anthropic's
server-side fallback for requests a safety classifier declines.

## Run it locally

From the repository root, with `ANTHROPIC_API_KEY` set (or after `ant auth login`):

```bash
python3 scripts/build_dashboard.py
NAMA_CHAT_ALLOW_LOCALHOST=true uv run --python 3.12 --with-requirements chat/requirements.txt uvicorn --factory chat.server:app_from_env --port 8765
python3 -m http.server 8793 --directory site
```

Then open <http://localhost:8793/ask.html>. A page on localhost talks to `http://127.0.0.1:8765`.

## Deploy to Cloud Run

Once, in Google Cloud Shell, in the same project as Ask AREE or another:

```bash
bash scripts/setup_cloud_run.sh PROJECT_ID
```

It creates an image repository, a secret for the API key (it asks for the key), two service
accounts, and lets GitHub Actions in this repository deploy without a key file. It prints the
`gh variable set` commands for the repository variables the workflow reads.

Then run the **Deploy chat service** workflow (`.github/workflows/chat-deploy.yml`); it also runs
on every push that changes `chat/`. Its summary prints the service address. Set that as the
repository variable `CHAT_API_URL` and rerun the **Dashboard** workflow: the site build writes
it into `data.json`, where the page finds it. Until then the page says the chat isn't live.

Bot check (optional): create a Cloudflare Turnstile widget for `sr320.github.io`, store its
secret in Secret Manager as `nama-cush-turnstile-secret` (readable by the runtime service
account), set the repository variable `TURNSTILE_SITE_KEY`, and redeploy.

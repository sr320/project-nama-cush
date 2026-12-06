# Ask nama cush chat service (chat/README.md).
#
# Build from the repository root:
#   docker build -f chat/Dockerfile -t nama-cush-chat .
# Run (the service reads its settings from NAMA_CHAT_* variables):
#   docker run -p 8080:8080 -e ANTHROPIC_API_KEY=... nama-cush-chat
#
# The image holds only the code. It reads data.json and PLAN.md from the published
# site and repository, so it follows the dashboard's rebuilds without a redeploy.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

WORKDIR /app
COPY chat/requirements.txt /tmp/requirements.txt
RUN pip install -r /tmp/requirements.txt
COPY chat ./chat

RUN useradd --create-home --uid 10001 nama
USER nama

ENV NAMA_CHAT_DATA_SOURCE=https://sr320.github.io/project-nama-cush/data.json \
    NAMA_CHAT_PLAN_SOURCE=https://raw.githubusercontent.com/sr320/project-nama-cush/main/PLAN.md \
    NAMA_CHAT_TRUST_PROXY=true \
    PORT=8080
EXPOSE 8080
CMD ["sh", "-c", "exec uvicorn --factory chat.server:app_from_env --host 0.0.0.0 --port \"$PORT\""]

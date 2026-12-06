// Ask nama cush: the chat box on site/ask.html. It streams answers from the chat
// service (chat/, chat/README.md) as server-sent events over fetch.
(() => {
  "use strict";

  // Cloudflare Turnstile site key. Normally empty: the service reports its own key in
  // /api/health when it requires a bot check. Set it only to override that.
  const TURNSTILE_SITE_KEY = "";
  const LOCAL_ADDRESS = /^https?:\/\/(localhost|127\.0\.0\.1)(:\d+)?$/;
  const LOCAL_API = "http://127.0.0.1:8765";

  const $ = id => document.getElementById(id);
  const root = $("ask");
  if (!root) return;
  const statusLine = $("aa-status");
  const messages = $("aa-messages");
  const form = $("aa-form");
  const input = $("aa-input");
  const send = $("aa-send");

  let API = "";
  let conversationId = null;
  let busy = false;
  let available = false;
  let turnstileRequired = false;
  let turnstileWidget = null;
  let turnstileToken = null;

  function el(tag, className, text) {
    const node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function setStatus(text, warn = false) {
    statusLine.className = warn ? "aa-status warn" : "aa-status";
    statusLine.textContent = text;
  }

  function setBusy(value) {
    busy = value;
    send.disabled = value || !available;
    input.disabled = !available;
    root.querySelectorAll(".aa-example").forEach(b => { b.disabled = value || !available; });
  }

  // ------------------------------------------------------------ rendering

  function renderMarkdown(target, markdown) {
    if (!window.DOMPurify || !window.marked) {
      target.textContent = markdown;
      return;
    }
    // Claude's text is untrusted: parse, then sanitize before it reaches the page.
    target.innerHTML = window.DOMPurify.sanitize(window.marked.parse(markdown));
    target.querySelectorAll("a[href]").forEach(a => {
      if (/^https?:/.test(a.getAttribute("href"))) { a.target = "_blank"; a.rel = "noopener"; }
    });
  }

  function addMessage(role) {
    const message = el("div", `aa-msg aa-${role}`);
    messages.append(message);
    return message;
  }

  function newAnswer() {
    const message = addMessage("assistant");
    const answer = el("div", "aa-answer");
    const progress = el("div", "aa-progress", "Thinking…");
    message.append(answer, progress);
    return { message, answer, progress, text: "", pending: false, finished: false };
  }

  function appendText(state, text) {
    state.text += text;
    state.progress.hidden = true;
    if (!state.pending) {
      state.pending = true;
      requestAnimationFrame(() => { state.pending = false; renderMarkdown(state.answer, state.text); });
    }
  }

  function showNotice(state, text, danger = false) {
    state.message.append(el("div", danger ? "aa-notice danger" : "aa-notice", text));
  }

  function finish(state, interrupted) {
    if (state.finished) return;
    state.finished = true;
    if (state.text) renderMarkdown(state.answer, state.text);
    state.progress.remove();
    if (interrupted) showNotice(state, "The answer was interrupted. Try asking again.");
  }

  // ------------------------------------------------------------ the service

  async function* readEvents(response) {
    const reader = response.body.getReader();
    const decoder = new TextDecoder();
    let buffer = "";
    for (;;) {
      const { value, done } = await reader.read();
      if (done) break;
      buffer += decoder.decode(value, { stream: true }).replace(/\r\n/g, "\n");
      let end;
      while ((end = buffer.indexOf("\n\n")) >= 0) {
        const block = buffer.slice(0, end);
        buffer = buffer.slice(end + 2);
        const data = block.split("\n").filter(l => l.startsWith("data: ")).map(l => l.slice(6)).join("\n");
        if (data) yield JSON.parse(data);
      }
    }
  }

  function handle(state, event) {
    switch (event.type) {
      case "start": conversationId = event.conversation_id; break;
      case "text": appendText(state, event.text); break;
      case "notice": showNotice(state, event.text); break;
      case "error":
        showNotice(state, event.message, true);
        if (event.code === "conversation_limit") conversationId = null;
        finish(state, false);
        break;
      case "done": finish(state, false); break;
      default: break;
    }
  }

  async function ask(question, { fromInput = false } = {}) {
    if (busy || !available) return;
    if (turnstileRequired && !turnstileToken) {
      setStatus("The verification check is still loading. Try again in a moment.", true);
      return;
    }
    if (fromInput) input.value = "";
    setBusy(true);
    addMessage("user").textContent = question;
    const state = newAnswer();
    state.message.scrollIntoView({ behavior: "smooth", block: "nearest" });
    try {
      const response = await fetch(`${API}/api/chat`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ message: question, conversation_id: conversationId, turnstile_token: turnstileToken }),
      });
      resetTurnstile();
      if (!response.ok) {
        const body = await response.json().catch(() => ({}));
        showNotice(state, body.message || `The chat service answered with an error (${response.status}).`, true);
        finish(state, false);
        return;
      }
      for await (const event of readEvents(response)) handle(state, event);
      finish(state, !state.finished);
    } catch (_) {
      showNotice(state, "Couldn't reach the chat service. Check your connection and try again.", true);
      finish(state, false);
    } finally {
      setBusy(false);
      input.focus();
    }
  }

  // ------------------------------------------------------------ bot check

  function resetTurnstile() {
    turnstileToken = null;
    if (turnstileWidget !== null && window.turnstile) window.turnstile.reset(turnstileWidget);
  }

  function loadTurnstile(siteKey) {
    const script = document.createElement("script");
    script.src = "https://challenges.cloudflare.com/turnstile/v0/api.js?render=explicit";
    script.async = true;
    script.onload = () => {
      turnstileWidget = window.turnstile.render("#aa-turnstile", {
        sitekey: siteKey,
        callback: token => { turnstileToken = token; },
        "expired-callback": () => { turnstileToken = null; },
      });
    };
    document.head.append(script);
  }

  // ------------------------------------------------------------ start

  // A page served from localhost talks to a local service; ?api= may point it
  // elsewhere, but only at another local address. The published page reads the
  // service's address from data.json, where the site build puts $CHAT_API_URL.
  async function findApi() {
    const override = new URLSearchParams(location.search).get("api");
    if (override && LOCAL_ADDRESS.test(override)) return override;
    if (["localhost", "127.0.0.1"].includes(location.hostname)) return LOCAL_API;
    try {
      const data = await (await fetch("data.json", { cache: "no-store" })).json();
      return /^https:\/\//.test(data.chat_api || "") ? data.chat_api : "";
    } catch (_) {
      return "";
    }
  }

  async function connect() {
    API = await findApi();
    if (!API) {
      setStatus("The chat isn't live yet. The dashboard has the same information.", true);
      setBusy(false);
      return;
    }
    try {
      const health = await (await fetch(`${API}/api/health`)).json();
      if (!health.accepting_questions) {
        setStatus("The chat has reached today's limit. The dashboard has the same information.", true);
      } else if (health.turnstile && !(TURNSTILE_SITE_KEY || health.turnstile_site_key)) {
        setStatus("The chat requires a verification check this page isn't configured for.", true);
      } else {
        available = true;
        turnstileRequired = Boolean(health.turnstile);
        if (turnstileRequired) loadTurnstile(TURNSTILE_SITE_KEY || health.turnstile_site_key);
        const built = health.data_build
          ? ` as of ${new Date(health.data_build).toLocaleString(undefined, { dateStyle: "medium", timeStyle: "short" })}` : "";
        setStatus(`Answers come from the dashboard's data and the project plan${built}.`);
      }
    } catch (_) {
      setStatus("The chat isn't reachable right now. The dashboard has the same information.", true);
    }
    setBusy(false);
  }

  form.addEventListener("submit", e => {
    e.preventDefault();
    const question = input.value.trim();
    if (!question) return;
    ask(question, { fromInput: true });
  });
  input.addEventListener("keydown", e => {
    if (e.key === "Enter" && !e.shiftKey && !e.isComposing) { e.preventDefault(); form.requestSubmit(); }
  });
  root.querySelectorAll(".aa-example").forEach(button => {
    button.addEventListener("click", () => ask(button.textContent.trim()));
  });
  $("aa-new").addEventListener("click", () => {
    if (busy) return;
    conversationId = null;
    messages.replaceChildren();
    input.focus();
  });

  connect();
})();

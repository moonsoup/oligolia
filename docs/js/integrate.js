// Workflow Integration Request form — submits to a small Cloudflare Worker
// (cloudflare-worker/issue-proxy.js in this repo) that holds a repo-scoped
// GitHub token server-side and files the issue via the GitHub API. The
// browser never sees a token and never navigates to github.com — the whole
// flow stays on this page, including the success/error message.
//
// While WORKER_URL is still the placeholder, the form opens a prefilled GitHub
// issue instead, using the workflow_integration_request template.
//
// WORKER_URL must point at your deployed Worker (see
// cloudflare-worker/README.md for setup). Until it's deployed, submissions
// will fail gracefully to the error box, which links to the plain GitHub
// template as a fallback.
const WORKER_URL = "https://oligolia-issue-proxy.YOUR-SUBDOMAIN.workers.dev/submit";

const form = document.getElementById("integrate-form");
const submitBtn = document.getElementById("submit-btn");
const submitStatus = document.getElementById("submit-status");
const successBox = document.getElementById("success-box");
const errorBox = document.getElementById("error-box");
const successLink = document.getElementById("success-link");
const successNum = document.getElementById("success-num");

let submitted = false; // guards against double-submit (double-click, Enter+click)

const useWorker = !WORKER_URL.includes("YOUR-SUBDOMAIN");
const NEW_ISSUE_URL = "https://github.com/moonsoup/oligolia/issues/new";
const MAX_URL = 7000; // GitHub rejects very long addresses

if (!useWorker) {
  document.getElementById("github-note").hidden = false;
  submitBtn.textContent = "Continue on GitHub";
}

// An edited form must not leave a link behind that still holds the old text.
function dropReadyLink() {
  document.getElementById("ready-box").hidden = true;
  document.getElementById("ready-link").href = "#";
}
if (!useWorker) {
  const formEl = document.getElementById("integrate-form");
  formEl.addEventListener("input", dropReadyLink);
  formEl.addEventListener("change", dropReadyLink);
}

// GitHub prefills issue-form fields by their id. It does not prefill checkboxes
// reliably, so the chosen steps go in as text under "constraints".
function githubUrl(p) {
  const steps = p.steps_needed.length
    ? "Workflow steps involved: " + p.steps_needed.join("; ")
    : "";
  const short = {
    template: "workflow_integration_request.yml",
    title: p.title.slice(0, 200),
    org: p.org.slice(0, 200),
    "system-type": p.system_type,
    priority: p.priority,
  };
  const long = {
    "input-shape": p.input_shape,
    "output-shape": p.output_shape,
    "example-workflow": p.example_workflow,
    constraints: [p.constraints, steps].filter(Boolean).join("\n\n"),
  };
  const build = (fields) =>
    NEW_ISSUE_URL + "?" +
    new URLSearchParams(Object.entries(fields).filter(([, v]) => v)).toString();
  const full = build({ ...short, ...long });
  return full.length <= MAX_URL && p.title.length <= 200 && p.org.length <= 200
    ? { url: full, truncated: false }
    : { url: build({ ...short, constraints: steps }), truncated: true };
}

form.addEventListener("submit", async (e) => {
  e.preventDefault();
  if (submitted) return;

  // Honeypot: real visitors never fill this hidden field in. If it's
  // filled, silently pretend to succeed rather than tipping off a bot.
  const honeypot = document.getElementById("website").value.trim();
  if (useWorker && honeypot) {
    submitted = true;
    showSuccess(null, null);
    return;
  }

  if (!form.checkValidity()) {
    form.reportValidity();
    return;
  }

  const steps = Array.from(
    document.querySelectorAll('#steps-needed input[type="checkbox"]:checked')
  ).map((cb) => cb.value);

  const payload = {
    title: document.getElementById("title").value.trim(),
    org: document.getElementById("org").value.trim(),
    system_type: document.getElementById("system-type").value,
    steps_needed: steps,
    input_shape: document.getElementById("input-shape").value.trim(),
    output_shape: document.getElementById("output-shape").value.trim(),
    example_workflow: document.getElementById("example-workflow").value.trim(),
    constraints: document.getElementById("constraints").value.trim(),
    priority: document.getElementById("priority").value,
  };

  if (!useWorker) {
    // The form stays filled in and usable: nothing has been sent yet.
    const { url, truncated } = githubUrl(payload);
    document.getElementById("ready-link").href = url;
    document.getElementById("ready-long").hidden = !truncated;
    const box = document.getElementById("ready-box");
    box.hidden = false;
    window.open(url, "_blank", "noopener");
    box.scrollIntoView({ behavior: "smooth", block: "center" });
    return;
  }

  submitBtn.disabled = true;
  submitStatus.textContent = "Submitting…";
  errorBox.hidden = true;

  try {
    const res = await fetch(WORKER_URL, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    if (!data.ok) throw new Error(data.error || "unknown error");

    submitted = true;
    showSuccess(data.issue_url, data.issue_number);
  } catch (err) {
    submitBtn.disabled = false;
    submitStatus.textContent = "";
    errorBox.hidden = false;
    console.error("Workflow integration submission failed:", err);
  }
});

function showSuccess(issueUrl, issueNumber) {
  form.querySelectorAll("input, select, textarea, button").forEach((el) => {
    el.disabled = true;
  });
  submitStatus.textContent = "";
  if (issueUrl) {
    successLink.href = issueUrl;
    successNum.textContent = issueNumber;
  } else {
    // Honeypot path — no real issue was created; keep the message generic.
    successLink.href = "https://github.com/moonsoup/oligolia/issues";
    successNum.textContent = "";
  }
  successBox.hidden = false;
  successBox.scrollIntoView({ behavior: "smooth", block: "center" });
}

// The form is built from options.json (see args.js for how values become
// command line arguments); the Rust side (src-tauri/src/main.rs) reads and
// writes files and runs maracluster.
"use strict";

const { invoke } = window.__TAURI__.core;
const { listen } = window.__TAURI__.event;
const dialog = window.__TAURI__.dialog;
const $ = id => document.getElementById(id);

let options = [];
let running = false, stopping = false;

function log(text) {
  const el = $("log");
  const atBottom = el.scrollHeight - el.scrollTop - el.clientHeight < 30;
  el.append(text + "\n");
  if (atBottom) el.scrollTop = el.scrollHeight;
}

const idOf = flag => "opt" + flag;

function el(tag, attrs = {}, ...children) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined) e[k] = v;
  e.append(...children);
  return e;
}

function filters(o) {
  return o.extensions ? [{ name: o.extensions.join(", "), extensions: o.extensions }] : [];
}

// One labelled field per option, in the order of options.json.
function renderField(o) {
  const id = idOf(o.flag);
  const info = el("span", { className: "info", title: o.help, tabIndex: 0, ariaLabel: o.help }, "ⓘ");
  const label = el("label", { className: "label", htmlFor: id }, o.label, " ", info);
  const num = (extra = {}) => el("input", { id, type: "number", min: o.min, max: o.max, step: o.step ?? "any",
    placeholder: o.placeholder, ...extra });
  let control;
  switch (o.type) {
    case "file-list": {
      const list = el("select", { id, multiple: true, size: 4, className: "file-list" });
      const add = el("button", { type: "button" }, "Add files…");
      const remove = el("button", { type: "button" }, "Remove selected");
      add.onclick = async () => {
        const files = await dialog.open({ multiple: true, filters: filters(o) });
        for (const f of files || []) list.append(el("option", { value: f }, f));
      };
      remove.onclick = () => [...list.selectedOptions].forEach(opt => opt.remove());
      control = el("div", { className: "stack" }, list, el("div", { className: "row" }, add, remove));
      break;
    }
    case "folder":
    case "save-file": {
      const input = el("input", { id, type: "text", placeholder: o.placeholder, spellcheck: false });
      const browse = el("button", { type: "button" }, "Browse…");
      browse.onclick = async () => {
        const p = o.type === "folder"
          ? await dialog.open({ directory: true })
          : await dialog.save({ filters: filters(o), defaultPath: input.value || undefined });
        if (p) input.value = p;
      };
      control = el("div", { className: "row" }, input, browse);
      break;
    }
    case "number":
      control = num();
      break;
    case "number-unit":
      control = el("div", { className: "row" }, num(),
        el("select", { id: id + "-unit", ariaLabel: o.label + " unit" },
          ...o.units.map(u => el("option", { value: u }, u))));
      break;
    case "select":
      control = el("select", { id },
        el("option", { value: "" }, "default" + (o.placeholder ? " (" + o.placeholder + ")" : "")),
        ...o.choices.map(c => el("option", { value: c }, c)));
      break;
    case "checkbox":
      return el("div", { className: "field check" },
        el("input", { id, type: "checkbox" }), label);
    case "text":
      control = el("input", { id, type: "text", placeholder: o.placeholder, spellcheck: false });
      break;
    default:
      throw new Error("options.json: unknown type " + o.type + " for " + o.flag);
  }
  return el("div", { className: o.type === "file-list" ? "field field-grow" : "field" }, label, control);
}

function getValues() {
  const values = { extra: $("extra").value };
  for (const o of options) {
    const e = $(idOf(o.flag));
    if (o.type === "file-list") values[o.flag] = [...e.options].map(opt => opt.value);
    else if (o.type === "checkbox") values[o.flag] = e.checked;
    else if (o.type === "number-unit") values[o.flag] = { value: e.value, unit: $(idOf(o.flag) + "-unit").value };
    else values[o.flag] = e.value;
  }
  return values;
}

function setValues(values) {
  $("extra").value = values.extra;
  for (const o of options) {
    const e = $(idOf(o.flag)), v = values[o.flag];
    if (o.type === "file-list") e.replaceChildren(...v.map(f => el("option", { value: f }, f)));
    else if (o.type === "checkbox") e.checked = v;
    else if (o.type === "number-unit") { e.value = v.value; $(idOf(o.flag) + "-unit").value = v.unit; }
    else {
      // a value the dropdown does not offer would otherwise vanish silently
      if (o.type === "select" && v && !o.choices.includes(v)) e.append(el("option", { value: v }, v));
      e.value = v;
    }
  }
}

// Checks the form, creates the output folder and writes the list of spectrum
// files into it; returns the arguments after "maracluster batch", or null.
async function prepare() {
  const values = getValues();
  const problems = MaraArgs.validate(options, values);
  if (problems.length) {
    problems.forEach(log);
    return null;
  }
  const listOpt = options.find(o => o.type === "file-list");
  const folder = values["--output-folder"].trim();
  const sep = folder.includes("\\") && !folder.includes("/") ? "\\" : "/";
  const batchFile = folder.replace(/[\\/]+$/, "") + sep + "file_list.txt";
  try {
    await invoke("mkdir", { path: folder });
    await invoke("write_text", { path: batchFile, text: values[listOpt.flag].join("\n") + "\n" });
  } catch (e) {
    log("Could not write to the output folder: " + e);
    return null;
  }
  return MaraArgs.buildArgs(options, values, batchFile);
}

async function onRun() {
  if (running) {
    log("Stopping MaRaCluster.");
    stopping = true;
    await invoke("stop").catch(e => log("Could not stop MaRaCluster: " + e));
    return;
  }
  const args = await prepare();
  if (!args) { log("Could not start MaRaCluster, fix the issues above and try again."); return; }
  log("Command: maracluster batch " + MaraArgs.joinArgs(args));
  try {
    await invoke("run", { args: ["batch", ...args] });
    setRunning(true);
  } catch (e) {
    log("MaRaCluster failed to start: " + e);
  }
}

function setRunning(r) {
  running = r;
  stopping = false;
  $("run").textContent = r ? "Stop MaRaCluster" : "Run MaRaCluster";
  $("run").classList.toggle("danger", r);
}

async function saveParams() {
  const args = await prepare();
  if (!args) { log("Could not save the parameter file, fix the issues above and try again."); return; }
  const path = await dialog.save({ defaultPath: "maracluster_params.txt" });
  if (!path) return;
  try {
    await invoke("write_text", { path, text: MaraArgs.joinArgs(args) + "\n" });
    log("Saved parameters to " + path);
  } catch (e) {
    log("Could not save the parameter file: " + e);
  }
}

async function openParams() {
  const path = await dialog.open({ multiple: false });
  if (!path) return;
  try {
    const { values, batchFile, problems } = MaraArgs.parseParams(options, await invoke("read_text", { path }));
    problems.forEach(p => log("In " + path + ": " + p));
    if (batchFile) {
      try {
        const listOpt = options.find(o => o.type === "file-list");
        values[listOpt.flag] = (await invoke("read_text", { path: batchFile }))
          .split(/\r?\n/).map(s => s.trim()).filter(Boolean);
      } catch (e) {
        log("Could not read the list of spectrum files: " + e);
      }
    }
    setValues(values);
    log("Loaded parameters from " + path);
  } catch (e) {
    log("Could not read the parameter file: " + e);
  }
}

async function saveLog() {
  const path = await dialog.save({ defaultPath: "maracluster.log",
    filters: [{ name: "Log file", extensions: ["log", "txt"] }] });
  if (!path) return;
  await invoke("write_text", { path, text: $("log").textContent })
    .then(() => log("Saved log to " + path), e => log("Could not save the log: " + e));
}

async function main() {
  options = await (await fetch("options.json")).json();
  for (const o of options)
    $(o.section === "advanced" ? "advanced-options" : "main-options").append(renderField(o));
  setValues(MaraArgs.defaultValues(options));

  $("run").onclick = onRun;
  $("open-params").onclick = openParams;
  $("save-params").onclick = saveParams;
  $("clear-log").onclick = () => $("log").replaceChildren();
  $("save-log").onclick = saveLog;
  $("help").onclick = () => $("help-dialog").showModal();
  for (const f of document.querySelectorAll("form")) f.onsubmit = e => { if (f.method !== "dialog") e.preventDefault(); };
  document.addEventListener("keydown", e => {
    if (!(e.ctrlKey || e.metaKey)) return;
    if (e.key === "o") { e.preventDefault(); openParams(); }
    if (e.key === "s") { e.preventDefault(); saveParams(); }
  });
  // links open in the system browser, not in the app window
  document.addEventListener("click", e => {
    const a = e.target.closest("a[href^='http']");
    if (a) { e.preventDefault(); window.__TAURI__.shell.open(a.href); }
  });

  await listen("output", e => log(e.payload));
  await listen("exit", e => {
    const code = e.payload;
    log(stopping ? "MaRaCluster was stopped."
      : code === 0 ? "MaRaCluster finished successfully."
      : "MaRaCluster failed (exit code " + code + ").");
    setRunning(false);
  });

  $("version").textContent = "MaRaCluster v" + await window.__TAURI__.app.getVersion();
}

main().catch(e => log("Error: " + e));

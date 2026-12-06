// Command line building and parameter file parsing, kept free of Tauri so
// that node --test can run it (args.test.js). Loaded as a plain script in the
// page, where it defines the global MaraArgs.
(function (root) {
  "use strict";

  // Splits a command line into arguments: whitespace separates them, double
  // quotes group them, and inside quotes \" and \\ stand for " and \.
  function splitArgs(line) {
    const args = [];
    let cur = "", inQuotes = false, started = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (inQuotes) {
        if (c === "\\" && (line[i + 1] === '"' || line[i + 1] === "\\")) cur += line[++i];
        else if (c === '"') inQuotes = false;
        else cur += c;
      } else if (c === '"') {
        inQuotes = started = true;
      } else if (/\s/.test(c)) {
        if (started) args.push(cur);
        cur = ""; started = false;
      } else {
        cur += c; started = true;
      }
    }
    if (inQuotes) throw new Error("unclosed quote in: " + line);
    if (started) args.push(cur);
    return args;
  }

  function quoteArg(a) {
    return a === "" || /[\s"]/.test(a) ? '"' + a.replace(/(["\\])/g, "\\$1") + '"' : a;
  }

  function joinArgs(args) {
    return args.map(quoteArg).join(" ");
  }

  // The empty form: defaults filled in, everything else blank.
  function defaultValues(options) {
    const values = { extra: "" };
    for (const o of options) {
      const d = o.default === undefined ? "" : String(o.default);
      if (o.type === "file-list") values[o.flag] = [];
      else if (o.type === "checkbox") values[o.flag] = false;
      else if (o.type === "number-unit") values[o.flag] = { value: d, unit: o.units[0] };
      else values[o.flag] = d;
    }
    return values;
  }

  // Problems that block a run, as messages; empty if there are none.
  function validate(options, values) {
    const problems = [];
    for (const o of options) {
      const v = values[o.flag];
      const empty = o.type === "file-list" ? v.length === 0
        : o.type === "number-unit" ? String(v.value).trim() === "" : String(v).trim() === "";
      if (o.required && empty) problems.push(o.label + " is not set.");
      const num = o.type === "number-unit" ? v.value : v;
      if ((o.type === "number" || o.type === "number-unit") && String(num).trim() !== "") {
        const n = Number(num);
        if (!isFinite(n)) problems.push(o.label + ": \"" + num + "\" is not a number.");
        else if ((o.min !== undefined && n < o.min) || (o.max !== undefined && n > o.max))
          problems.push(o.label + " must be between " + (o.min ?? "-inf") + " and " + (o.max ?? "inf") + ".");
      }
    }
    try { splitArgs(values.extra); } catch (e) { problems.push("Extra parameters: " + e.message + "."); }
    return problems;
  }

  // The arguments after "maracluster batch". An empty field is left out, so
  // the command line default applies; a field with a GUI default falls back
  // to it. batchFile is the file the file-list option is written to.
  function buildArgs(options, values, batchFile) {
    const args = [];
    for (const o of options) {
      const v = values[o.flag];
      if (o.type === "file-list") {
        if (v.length) args.push(o.flag, batchFile);
      } else if (o.type === "checkbox") {
        if (v) args.push(o.flag);
      } else if (o.type === "number-unit") {
        const n = String(v.value).trim() || (o.default === undefined ? "" : String(o.default));
        if (n !== "") args.push(o.flag, n + v.unit);
      } else {
        const s = String(v).trim() || (o.default === undefined ? "" : String(o.default));
        if (s !== "") args.push(o.flag, s);
      }
    }
    return args.concat(splitArgs(values.extra));
  }

  // Reads a parameter file: command line arguments, possibly over several
  // lines, lines starting with # ignored. Arguments for options the form does
  // not show go to values.extra. The file-list option gets the path of its
  // batch file in batchFile; the caller reads the file and fills the list.
  function parseParams(options, text) {
    const byFlag = new Map(options.map(o => [o.flag, o]));
    const tokens = [];
    for (const line of text.split(/\r?\n/)) {
      if (line.trim() === "" || line.trim()[0] === "#") continue;
      tokens.push(...splitArgs(line));
    }
    const values = defaultValues(options), extra = [], problems = [];
    let batchFile = null;
    for (let i = 0; i < tokens.length; i++) {
      const o = byFlag.get(tokens[i]);
      if (!o) { extra.push(tokens[i]); continue; }
      if (o.type === "checkbox") { values[o.flag] = true; continue; }
      if (i + 1 >= tokens.length) { problems.push(o.flag + " has no value."); continue; }
      const v = tokens[++i];
      if (o.type === "file-list") batchFile = v;
      else if (o.type === "number-unit") {
        const unit = o.units.find(u => v.endsWith(u));
        // no unit: the first one, as maracluster assumes (ppm)
        values[o.flag] = { value: unit ? v.slice(0, -unit.length) : v, unit: unit || o.units[0] };
      } else values[o.flag] = v;
    }
    values.extra = joinArgs(extra);
    return { values, batchFile, problems };
  }

  const api = { splitArgs, joinArgs, defaultValues, validate, buildArgs, parseParams };
  if (typeof module !== "undefined") module.exports = api;
  else root.MaraArgs = api;
})(this);

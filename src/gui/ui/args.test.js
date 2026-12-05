// Run with: node --test src/gui/ui/args.test.js
const test = require("node:test");
const assert = require("node:assert");
const path = require("node:path");
const fs = require("node:fs");
const A = require("./args.js");

const options = JSON.parse(fs.readFileSync(path.join(__dirname, "options.json"), "utf8"));

test("splitArgs handles quotes and escapes", () => {
  assert.deepStrictEqual(A.splitArgs('  -a "b c"  d\\e "x\\"y\\\\" "" '), ["-a", "b c", "d\\e", 'x"y\\', ""]);
  assert.throws(() => A.splitArgs('"open'));
});

test("joinArgs round-trips through splitArgs", () => {
  const args = ["--specOut", "C:\\My Data\\out.mgf", "plain", 'a"b', ""];
  assert.deepStrictEqual(A.splitArgs(A.joinArgs(args)), args);
});

test("buildArgs: defaults, empty advanced fields left out, checkboxes, extra", () => {
  const v = A.defaultValues(options);
  v["--batch"] = ["/data/a.mzML"];
  v["--output-folder"] = "/out dir";
  v["--addSpecIds"] = true;
  v["--prefix"] = "  ";
  v.extra = '--verbatim 4 --lib "/my lib.mgf"';
  assert.deepStrictEqual(A.buildArgs(options, v, "/out dir/file_list.txt"), [
    "--batch", "/out dir/file_list.txt", "--output-folder", "/out dir",
    "--pvalThreshold", "-10", "--precursorTolerance", "20ppm", "--addSpecIds",
    "--verbatim", "4", "--lib", "/my lib.mgf"]);
});

test("validate reports missing required fields and bad numbers", () => {
  const v = A.defaultValues(options);
  v["--pvalThreshold"] = "5";
  v["--precursorTolerance"] = { value: "abc", unit: "Da" };
  v.extra = '"open';
  const p = A.validate(options, v);
  assert.strictEqual(p.length, 5, p.join("\n"));
  v["--batch"] = ["a.ms2"]; v["--output-folder"] = "o"; v["--pvalThreshold"] = "-5";
  v["--precursorTolerance"].value = "0.5"; v.extra = "";
  assert.deepStrictEqual(A.validate(options, v), []);
});

test("parseParams reads a Qt-era parameter file", () => {
  const text = "# saved by the Qt GUI\n --batch /out/file_list.txt --output-folder /out --pvalThreshold -15 --precursorTolerance 5Da --specOut /out/c.mgf --verbatim 1 --unknown x\n";
  const r = A.parseParams(options, text);
  assert.strictEqual(r.batchFile, "/out/file_list.txt");
  assert.strictEqual(r.values["--output-folder"], "/out");
  assert.strictEqual(r.values["--pvalThreshold"], "-15");
  assert.deepStrictEqual(r.values["--precursorTolerance"], { value: "5", unit: "Da" });
  assert.strictEqual(r.values["--specOut"], "/out/c.mgf");
  assert.strictEqual(r.values["--verbatim"], "1"); // now a form field
  assert.strictEqual(r.values.extra, "--unknown x");
  assert.deepStrictEqual(r.problems, []);
});

test("parseParams: no unit means ppm, missing value is a problem", () => {
  const r = A.parseParams(options, "--precursorTolerance 10 --prefix");
  assert.deepStrictEqual(r.values["--precursorTolerance"], { value: "10", unit: "ppm" });
  assert.deepStrictEqual(r.problems, ["--prefix has no value."]);
});

test("buildArgs -> joinArgs -> parseParams round-trips", () => {
  const v = A.defaultValues(options);
  v["--batch"] = ["/a.mzML"];
  v["--output-folder"] = "/my out";
  v["--precursorTolerance"] = { value: "0.5", unit: "Da" };
  v["--consensusMethod"] = "ppm";
  v["--splitMassChargeStates"] = true;
  v.extra = '--lib "/x y.mgf"';
  const r = A.parseParams(options, A.joinArgs(A.buildArgs(options, v, "/my out/file_list.txt")));
  assert.strictEqual(r.batchFile, "/my out/file_list.txt");
  delete v["--batch"]; delete r.values["--batch"];
  assert.deepStrictEqual(r.values, v);
});

test("every option has the fields its type needs", () => {
  const types = ["file-list", "number", "number-unit", "select", "checkbox", "text", "folder", "save-file"];
  for (const o of options) {
    assert.ok(types.includes(o.type), o.flag);
    assert.ok(o.flag.startsWith("--") && o.label && o.help && ["main", "advanced"].includes(o.section), o.flag);
    if (o.type === "number-unit") assert.ok(o.units.length, o.flag);
    if (o.type === "select") assert.ok(o.choices.length, o.flag);
  }
});

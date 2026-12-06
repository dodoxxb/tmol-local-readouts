"use strict";

(() => {
  const el = (id) => document.getElementById(id);
  const data = window.READOUT;
  const integer = new Intl.NumberFormat("en");
  const colors = ["#087168", "#a04d2b"];
  const statusLabels = {
    ok: "Eligible endpoints",
    refused: "Refused occurrence",
    empty: "No eligible endpoints"
  };
  if (!data || !Array.isArray(data.cases) || !data.refinement || !data.ranking) {
    el("load-error").textContent = "The bundled evidence could not be read. Open the page with all files from the release directory.";
    el("load-error").hidden = false;
    return;
  }

  const count = (x) => Number.isFinite(x) ? integer.format(x) : "—";
  const text = (value, fallback = "—") =>
    typeof value === "string" && value.trim() ? value : fallback;
  const scoreText = (n, signed = false) =>
    (signed && n > 0 ? "+" : "") + n.toFixed(3).replace("-", "−");
  const caseId = (item) => String(item.id);
  const caseTitle = (id) => id.replace(/^([a-z0-9]{4})[-_:/ ]+(.+)$/i, "$1 / $2");
  el("total-cases").textContent = count(data.cases.length);
  el("total-queries").textContent = count(data.cases.reduce((n, entry) =>
    n + (Number.isFinite(entry.queries) ? entry.queries : 0), 0));

  function renderCase() {
    const item = data.cases.find((row) => caseId(row) === el("case-select").value);
    el("case-view").hidden = !item;
    if (!item) return;
    el("case-title").textContent = caseTitle(caseId(item));
    el("case-status").textContent = statusLabels[item.status] || item.status;
    el("case-status").dataset.state = item.status;
    el("case-reason").textContent = text(item.reason, item.status === "ok"
      ? "The deposited occurrence passed the heavy-site inventory check."
      : item.status === "empty" ? "The inventory matched; no query met the scoring criteria."
      : "The deposited occurrence failed the preparation check.");
    el("case-queries").textContent = count(item.queries);
    el("case-lost").textContent = count(item.lost);
    el("case-layout").textContent = typeof item.layout === "boolean"
      ? (item.layout ? "Matched" : "Different") : text(item.layout, "Unmeasured");
    el("case-replay").textContent = typeof item.replay === "number" && Number.isFinite(item.replay)
      ? "Max Δ " + item.replay.toExponential(2) : typeof item.replay === "boolean"
        ? (item.replay ? "Passed" : "Failed") : text(item.replay, "Unmeasured");
  }

  function filterCases() {
    const filter = el("case-filter").value;
    const select = el("case-select");
    const prior = select.value;
    const cases = data.cases.filter((item) => filter === "all" || item.status === filter);
    select.replaceChildren();
    for (const entry of cases) select.add(new Option(caseTitle(caseId(entry)), caseId(entry)));
    if (cases.some((item) => caseId(item) === prior)) select.value = prior;
    if (!cases.length) select.add(new Option("No matching requests", ""));
    select.disabled = !cases.length;
    renderCase();
  }
  el("case-select").addEventListener("change", renderCase);
  el("case-filter").addEventListener("change", filterCases);
  filterCases();

  const ref = data.refinement;
  const names = ref.names.map(String);
  let magnitude = true;
  const values = () => [ref.original, ref.redo].map((v) => v.map((n) => magnitude ? Math.abs(n) : n));
  const legend = el("chart-legend");
  names.forEach((name) => {
    const entry = document.createElement("span");
    entry.append(document.createElement("i"), document.createTextNode(name));
    legend.append(entry);
  });
  el("atom-symbol").textContent = ref.atom;
  const lysIndex = Math.max(0, names.findIndex((n) => /lys\s*96/i.test(n)));
  el("atom-explanation").textContent = "The signed " + names[lysIndex] + " interaction changes by " +
    scoreText(ref.redo[lysIndex] - ref.original[lysIndex], true) + " units. Heme atom " +
    ref.atom + " contributes " + scoreText(ref.delta, true) + " units to this change.";

  function drawChart() {
    const canvas = el("refinement-chart");
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    const box = canvas.getBoundingClientRect();
    const width = box.width, height = box.height;
    if (!width || !height) return;
    const scale = window.devicePixelRatio || 1;
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    ctx.setTransform(scale, 0, 0, scale, 0, 0);
    const series = values();
    const minVal = Math.min(0, ...series.flat()), maxVal = Math.max(0, ...series.flat());
    const rawStep = (maxVal - minVal) / 4 || 1;
    const base = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const stepRatio = rawStep / base;
    const step = base * (stepRatio < 1.5 ? 1 : stepRatio < 3.5 ? 2 : stepRatio < 7.5 ? 5 : 10);
    const low = Math.floor(minVal / step) * step, high = Math.max(low + step, Math.ceil(maxVal / step) * step);
    const top = 14, bottom = height - 30;
    const left = width > 450 ? 106 : 78, right = width - (width > 450 ? 82 : 59);
    const y = (v) => top + (high - v) * (bottom - top) / (high - low);
    ctx.font = '12px "IBM Plex Mono", monospace';
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    for (let i = 0; i <= Math.round((high - low) / step); i++) {
      const v = low + i * step, pos = y(v);
      ctx.strokeStyle = Math.abs(v) < 1e-10 ? "#aebfbc" : "#dce6e4";
      ctx.lineWidth = 1;
      ctx.beginPath();ctx.moveTo(45, pos);ctx.lineTo(width - 4, pos);ctx.stroke();
      ctx.fillStyle = "#536968";
      ctx.fillText(Math.abs(v) < 1e-10 ? "0" : v.toFixed(Math.max(0, -Math.floor(Math.log10(step)))).replace("-", "−"), 0, pos);
    }
    for (let i = 0; i < 2; i++) {
      const points = [[left, y(series[0][i])],[right,y(series[1][i])]];
      ctx.strokeStyle = colors[i];ctx.fillStyle = colors[i];ctx.lineWidth = 3;
      ctx.setLineDash(i === 1 ? [7,4] : []);
      ctx.beginPath();ctx.moveTo(...points[0]);ctx.lineTo(...points[1]);ctx.stroke();ctx.setLineDash([]);
      points.forEach(([x, ypos], timepoint) => {
        ctx.beginPath();
        if (i === 0) ctx.arc(x, ypos, 5.2, 0, Math.PI * 2);
        else {
          ctx.moveTo(x, ypos - 6);ctx.lineTo(x + 6, ypos);ctx.lineTo(x, ypos + 6);
          ctx.lineTo(x - 6, ypos);ctx.closePath();
        }
        ctx.fillStyle = colors[i];ctx.fill();
        const label = scoreText(series[timepoint][i]);
        ctx.textAlign = timepoint === 0 ? "left" : "right";
        ctx.font = '600 13px "IBM Plex Mono", monospace';
        const labelX = x + (timepoint === 0 ? 9 : -9);
        const above = i === (timepoint === 0 ? 0 : 1);
        const labelY = ypos + (above ? -13 : 14);
        ctx.lineWidth = 3;ctx.strokeStyle = "#fff";ctx.strokeText(label, labelX, labelY);
        ctx.fillText(label, labelX, labelY);
      });
    }
    ctx.font = '600 13px "Inter", Arial, sans-serif';
    ctx.fillStyle = "#3e5657";ctx.textAlign = "center";ctx.textBaseline = "bottom";
    ctx.fillText("Deposited", left, height);ctx.fillText("PDB-REDO", right, height);
  }

  function setScale(useMagnitude) {
    magnitude = useMagnitude;
    el("absolute-mode").setAttribute("aria-pressed", String(magnitude));
    el("signed-mode").setAttribute("aria-pressed", String(!magnitude));
    el("chart-unit").textContent = (magnitude ? "Absolute" : "Signed") + " electrostatic score · unweighted units";
    const table = el("model-table");table.replaceChildren();
    const series = values();
    names.forEach((name, i) => {
      const row = table.insertRow(), header = document.createElement("th");
      header.scope = "row";header.textContent = name;row.append(header);
      row.insertCell().textContent = scoreText(series[0][i]);
      row.insertCell().textContent = scoreText(series[1][i]);
    });
    drawChart();
  }
  el("absolute-mode").addEventListener("click", () => setScale(true));
  el("signed-mode").addEventListener("click", () => setScale(false));
  if ("ResizeObserver" in window) new ResizeObserver(drawChart).observe(el("refinement-chart").parentElement);
  else window.addEventListener("resize", drawChart);
  setScale(true);

  function selectRankSource(rounded) {
    const ranking = rounded ? data.ranking.rounded : data.ranking;
    if (!ranking) return;
    el("rank-raw").setAttribute("aria-pressed", String(!rounded));
    el("rank-rounded").setAttribute("aria-pressed", String(rounded));
    el("representation-description").textContent = rounded
      ? "Rounding can collapse distinct scores into an apparent tie. The export is tested on the same held-out endpoints."
      : "Original single-precision scores are compared on the held-out endpoints.";
    const fraction = ranking.heldout_endpoints > 0 ? ranking.reviewed / ranking.heldout_endpoints : null;
    el("rank-reviewed").textContent = count(ranking.reviewed);
    el("rank-total").textContent = "/ " + count(ranking.heldout_endpoints);
    el("review-meter").style.width = (fraction === null ? 0 : Math.min(100, Math.max(0, 100 * fraction))) + "%";
    el("review-rate").textContent = fraction === null ? "No held-out endpoint count available."
      : (100 * fraction).toFixed(1) + "% selected for double-precision recomputation.";
    el("rank-context").textContent = count(ranking.comparisons) + " held-out pair comparisons";
    el("rank-before").textContent = count(ranking.raw_wrong);
    el("rank-after").textContent = count(ranking.after_wrong);
  }
  el("rank-raw").addEventListener("click", () => selectRankSource(false));
  el("rank-rounded").addEventListener("click", () => selectRankSource(true));
  el("rank-rounded").disabled = !data.ranking.rounded;
  selectRankSource(false);

  let selectedReport = null, downloadName = "tmol-replay-example.json", fileGeneration = 0;
  const reportError = (message) => {
    el("report-error").textContent = message;
    el("report-error").hidden = !message;
  };
  function selectReport(report, filename, isExample) {
    window.validateReport(report);
    selectedReport = report;
    downloadName = filename.replace(/[^a-z0-9._-]+/gi, "-") || "tmol-replay.json";
    if (!/\.json$/i.test(downloadName)) downloadName += ".json";
    el("report-name").textContent = isExample ? "Bundled example" : filename;
    el("report-status").textContent = "Format checked. Replay the saved inputs in this browser or download the JSON for the native tools.";
    el("browser-replay").hidden = true;
    el("run-replay").disabled = typeof window.replayReport !== "function";
    const hasMetrics = report.source && Array.isArray(report.queries) && Array.isArray(report.atoms);
    el("report-metrics").hidden = !hasMetrics;
    if (hasMetrics) {
      el("report-component").textContent = caseTitle(text(report.source.case));
      el("report-size").textContent = count(report.atoms.length) + " / " + count(report.queries.length);
      el("report-backend").textContent = text(report.observed?.backend, "Unrecorded");
      const actual = report.observed?.values, expected = report.reference?.values;
      const delta = Array.isArray(actual) && actual.length && actual.length === expected?.length
        ? actual.reduce((largest, value, i) => Math.max(largest, Math.abs(value - expected[i])), 0) : null;
      el("report-delta").textContent = Number.isFinite(delta) ? delta.toExponential(2) : "Unrecorded";
    }
    el("report-preview").textContent = JSON.stringify(report, null, 2);
    el("export-report").disabled = false;
    el("reset-report").hidden = isExample;
    reportError("");
  }
  function loadExample() {
    fileGeneration++;
    try { selectReport(data.example, "tmol-replay-example.json", true); }
    catch (err) {
      selectedReport = null;
      el("export-report").disabled = true;
      el("run-replay").disabled = true;
      el("browser-replay").hidden = true;
      reportError("The bundled report could not be opened. " + String(err.message || err));
    }
  }
  el("open-report").addEventListener("click", () => el("file-input").click());
  el("file-input").addEventListener("change", async (event) => {
    const file = event.target.files[0];
    if (!file) return;
    const current = ++fileGeneration;
    event.target.value = "";
    try {
      const report = JSON.parse(await file.text());
      if (current === fileGeneration) selectReport(report, file.name, false);
    } catch (err) {
      if (current === fileGeneration) reportError("Could not open " + file.name + ". " + String(err.message || err));
    }
  });
  el("reset-report").addEventListener("click", loadExample);
  el("run-replay").addEventListener("click", () => {
    if (!selectedReport) return;
    try {
      const result = window.replayReport(selectedReport);
      if (!Number.isFinite(result.value_max) || !Number.isFinite(result.gradient_max) ||
          typeof result.consistent !== "boolean") throw Error("Invalid replay result.");
      el("replay-verdict").textContent = result.consistent
        ? "Browser replay agrees with the saved reference within tolerance."
        : "Browser replay differs from the saved reference beyond tolerance.";
      el("replay-differences").textContent = "Independent JavaScript FP64 calculation. Maximum absolute score difference " +
        result.value_max.toExponential(2) + " · maximum absolute gradient difference " +
        result.gradient_max.toExponential(2) + ".";
      el("browser-replay").dataset.consistent = String(result.consistent);
      el("browser-replay").hidden = false;
      reportError("");
    } catch (err) {
      el("browser-replay").hidden = true;
      reportError("Could not replay the selected report. " + String(err.message || err));
    }
  });
  el("export-report").addEventListener("click", () => {
    if (!selectedReport) return;
    const blob = new Blob([JSON.stringify(selectedReport, null, 2) + "\n"], {type:"application/json"});
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);link.download = downloadName;
    document.body.append(link);link.click();link.remove();
    const objectUrl = link.href;
    window.setTimeout(() => URL.revokeObjectURL(objectUrl), 10000);
  });
  loadExample();
})();

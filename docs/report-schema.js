"use strict";
(() => {
  const check = (ok, why) => { if (!ok) throw new Error(why); };
  const index = (x, n) => Number.isSafeInteger(x) && x >= 0 && x < n;
  const vector = (x, n) => Array.isArray(x) && x.length === n && x.every(Number.isFinite);
  window.validateReport = d => {
    check(d && d.schema === "tmol-issue/1" && d.channel === "fa_elec", "Unknown report format or energy channel.");
    const {source, atoms, queries, parameters: p, witness} = d;
    const hex = x => typeof x === "string" && /^[0-9a-f]{64}$/.test(x);
    check(source && typeof source.case === "string" && Array.isArray(source.occurrence) && source.occurrence.length === 5 &&
      hex(source.structure_sha256) && hex(source.capsule_sha256), "Missing source identity.");
    check(vector(p, 11) && p[3] > 0 && p[3] < p[4] - 1.25, "Invalid potential parameters.");
    check(Array.isArray(atoms) && atoms.length && atoms.every(a => a && Number.isSafeInteger(a.id) && a.id >= 0 &&
      vector(a.xyz, 3) && Number.isFinite(a.charge)) && new Set(atoms.map(a => a.id)).size === atoms.length, "Invalid atom list.");
    const seen = new Set(), used = new Set(), rows = new Set();
    check(Array.isArray(queries) && queries.length, "Missing queries.");
    for (const q of queries) {
      check(q && index(q.source, atoms.length) && Number.isSafeInteger(q.partner_block) && q.partner_block >= 0 &&
        Number.isFinite(q.weight) && Number.isSafeInteger(q.row) && q.row >= 0 && !rows.has(q.row), "Invalid query identity.");
      const key = q.source + "/" + q.partner_block;
      check(!seen.has(key) && Array.isArray(q.targets) && q.targets.length &&
        q.targets.every(b => index(b, atoms.length) && b !== q.source) && new Set(q.targets).size === q.targets.length, "Invalid edge list.");
      rows.add(q.row); seen.add(key); used.add(q.source);
      for (const b of q.targets) used.add(b);
    }
    check(used.size === atoms.length, "Atom without an incident query.");
    for (const data of [d.reference, d.observed]) {
      check(data && vector(data.values, queries.length) && Array.isArray(data.gradient) &&
        data.gradient.length === atoms.length && data.gradient.every(v => vector(v, 3)), "Invalid recorded output.");
    }
    check(witness && ((witness.kind === "score" && index(witness.index, queries.length)) ||
      (witness.kind === "gradient" && index(witness.index, atoms.length))), "Invalid witness.");
    return d;
  };

  function hermite(t, a, da, b, db, width) {
    const u = width * da, v = width * db;
    return [a + t * (u + t * (3 * (b - a) - 2 * u - v + t * (u + v + 2 * (a - b)))),
      (u + t * (6 * (b - a) - 4 * u - 2 * v + t * (3 * u + 3 * v + 6 * (a - b)))) / width];
  }
  function radial(d, p) {
    const [D, D0, S, min, max, offset, flat, low, dl, high, dh] = p;
    if (d < min - 0.25) return [flat, 0];
    if (d < min + 0.25) return hermite((d - min + 0.25) * 2, flat, 0, low, dl, 0.5);
    if (d >= max) return [0, 0];
    if (d >= max - 1) return hermite(d - max + 1, high, dh, 0, 0, 1);
    const t = d * S, e = Math.exp(-t), eps = D - 0.5 * (D - D0) * (2 + 2*t + t*t) * e;
    const dep = 0.5 * (D-D0) * d*d * S*S*S * e;
    return [322.0637 / (d*eps) - offset, -322.0637*(eps+d*dep)/(d*d*eps*eps)];
  }
  window.replayReport = input => {
    const d = window.validateReport(input);
    const gradient = d.atoms.map(() => [0, 0, 0]);
    let maxY = 0, maxG = 0;
    d.queries.forEach((row, i) => {
      const a = d.atoms[row.source];
      let value = 0;
      for (const j of row.targets) {
        const b = d.atoms[j], diff = a.xyz.map((x,k) => x-b.xyz[k]);
        const dist = Math.sqrt(diff.reduce((s,v) => s+v*v, 0));
        const [energy, deriv] = radial(dist,d.parameters), charge = a.charge*b.charge;
        value += charge * energy;
        if (dist) diff.forEach((dx,k) => {
          const step=row.weight * charge * deriv * dx / dist;
          gradient[row.source][k] += step; gradient[j][k] -= step;
        });
      }
      maxY = Math.max(maxY, Math.abs(value - d.reference.values[i]));
    });
    gradient.forEach((g,i) => g.forEach((v,k) => {
      maxG = Math.max(maxG, Math.abs(v - d.reference.gradient[i][k]));
    }));
    return {value_max:maxY, gradient_max:maxG, consistent:Math.max(maxY,maxG)<1e-10};
  };
})();

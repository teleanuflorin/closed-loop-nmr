const { DesignModel, mulberry32 } = require("./engine.js");
const D = JSON.parse(require("fs").readFileSync(require("path").join(__dirname, "../../../examples/results/web_data.json")));
const t0 = Date.now(); const model = new DesignModel(D); console.log("setup ms", Date.now() - t0);
for (const snr of [2, 0.3]) for (const truth of [0, 1]) {
  const rand = mulberry32(7);
  let logW = model.initialLogW(D.candidates.map(c => c.prior)); let clock = 0, steps = [];
  for (let step = 1; step < 30; step++) {
    const pm = model.candidatePosterior(logW);
    if (Math.max(...pm) >= D.stop) break;
    const t1 = Date.now();
    const all = model.designAll(logW, snr, D.model_error, 600, rand);
    const ms = Date.now() - t1;
    const best = all.reduce((a, b) => b.rate > a.rate ? b : a);
    if (step === 1) { const e = all.filter(r => r.t === 3 && r.x === 2 && r.ns === (snr === 2 ? 2 : 16))[0];
      console.log(`snr ${snr} truth ${truth} step1 design ${ms} ms; 1.25ppm/40ms EIG ${e.eig.toFixed(3)} rate ${e.rate.toFixed(3)}`); }
    const r = model.measure(logW, truth, best.t, best.x, best.ns, snr, D.model_error, rand);
    logW = r.logW; clock += best.time;
    steps.push(`${D.targets_ppm[best.t]}/${D.mix_ms[best.x]}ms/ns${best.ns} -> ${model.candidatePosterior(logW).map(v => v.toFixed(3)).join(",")}`);
  }
  console.log(`  ${steps.length} steps, ${(clock / 60).toFixed(1)} min:`, steps.join(" | "));
}

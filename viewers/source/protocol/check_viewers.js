// node viewers/source/protocol/check_viewers.js        for every viewers/*.html: (1) repeat the stored Python runs with the page's own engine and data and compare the odds
// after every experiment; (2) let the live design loop run on every hypothesis as the true structure and count the decisions.
const fs = require("fs"), path = require("path"), { unpack, Stage, Run, mulberry32, MIN_BITS } = require("./engine.js");
const dir = path.join(__dirname, "../.."), only = process.argv.slice(2);
(async () => {
  let bad = 0;
  for (const f of fs.readdirSync(dir).filter(f => f.endsWith(".html") && (!only.length || only.some(o => f.includes(o))))) {
    const m = fs.readFileSync(path.join(dir, f), "utf8").match(/<script id="data" type="application\/json">([\s\S]*?)<\/script>/); if (!m) continue;
    const D = JSON.parse(m[1]); if (!D.muT) continue;
    const T = new Stage(await unpack(D.muT), D.T, D), N = new Stage(await unpack(D.muN), D.N, D), prior = D.cands.map(c => c.prior); let worst = 0, n = 0;
    for (const r of D.runs) {
      const run = new Run(D, T, N, prior);
      for (const s of r.steps) { if (s.stage !== run.stage) run.toNoesy(); const q = run.record(s.e, s.ns, s.y, r.snr); n++; q.p.forEach((v, i) => worst = Math.max(worst, Math.abs(v - s.p[i]))); worst = Math.max(worst, Math.abs(q.clock - s.time_s) / s.time_s); }
    }
    const t0 = Date.now(), res = { right: 0, wrong: 0, open: 0 };
    D.cands.forEach((c, i) => {
      const rnd = mulberry32(7 + i), run = new Run(D, T, N, prior);
      for (;;) {
        const h = run.halt(); let best = null;
        if (!h) for (const x of run.S[run.stage].rank(run.w, 1000, run.left, rnd)) if (!best || x.rate > best.rate) best = x;
        if (h || best.bits < MIN_BITS) { if (run.stage === "T") { run.toNoesy(); continue; } break; }
        run.record(best.e, best.ns, run.measure(best.e, best.ns, i, 1000, rnd), 1000);
      }
      const q = run.byCons(run.p), top = q.indexOf(Math.max(...q)); res[q[top] < .99 ? "open" : top === c.cls ? "right" : "wrong"]++;
    });
    if (worst > .01) bad++;
    console.log(`${f.padEnd(28)} stored: ${n} experiments, largest difference in odds ${worst.toExponential(1)} ${worst > .01 ? "FAIL" : "ok"}   live, SNR 1000, constitution: ${JSON.stringify(res)}  ${((Date.now() - t0) / 1000 / D.cands.length).toFixed(1)} s per run`);
  }
  process.exit(bad ? 1 : 0);
})();

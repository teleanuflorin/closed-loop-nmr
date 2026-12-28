// TOCSY-then-NOESY design loop in the browser: JavaScript port of table(), eig() and loglik() (design_multi.py, selexp.py)
// and of the two-stage rule in design_tocsy_noesy.py. The predictions are precomputed with Spynach by export_case.py.
"use strict";
const STOP = 0.99, BUDGET_S = 3600, MAX_TOCSY = 4, MIN_BITS = 0.005, OUTER = 150;

function mulberry32(a) {
  return () => { a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
const normal = r => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(2 * Math.PI * r());
const entropy = p => { let h = 0; for (const q of p) if (q > 1e-300) h -= q * Math.log2(q); return h; };

async function unpack(p) {                         // see pack() in export_case.py
  const raw = Uint8Array.from(atob(p.z), c => c.charCodeAt(0));
  const b = new Uint8Array(await new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"))).arrayBuffer());
  const n = b.length / 2, K = p.shape.at(-1), S = p.step.length, q = new Int16Array(1), out = new Float32Array(n);
  for (let i = 0; i < n; i++) { q[0] = b[i] | (b[n + i] << 8); out[i] = q[0] * p.step[((i / K) | 0) % S]; }
  return { shape: p.shape, a: out };
}

class Stage {                                      // hypotheses H, experiments E, regions R, draws K of one kind of experiment
  constructor(mu, exps, D) { this.mu = mu.a; [this.H, this.E, this.R, this.K] = mu.shape; this.exps = exps; this.D = D; }
  start(p) { const w = new Float64Array(this.H * this.K); for (let h = 0; h < this.H; h++) w.fill(Math.log(Math.max(p[h], 1e-300) / this.K), h * this.K, (h + 1) * this.K); return w; }
  odds(w) {
    let mx = -Infinity; for (const v of w) if (v > mx) mx = v;
    const p = new Array(this.H).fill(0); let t = 0;
    for (let i = 0; i < w.length; i++) { const v = Math.exp(w[i] - mx); p[(i / this.K) | 0] += v; t += v; }
    return p.map(v => v / t);
  }
  time(e, ns) { const x = this.exps[e]; return (ns + x.dummy) * x.per_scan_s; }
  noise(snr, ns) { return this.D.sn1.map(s => s / snr / Math.sqrt(ns)); }
  // log-likelihood weights of every draw k < K0: inverse variances iv, mu*iv and the constant term
  prep(e, snr, ns, K0) {
    const { H, R, K, mu } = this, x = this.exps[e], sn = this.noise(snr, ns), N = H * K0, iv = new Float64Array(N * R), miv = new Float64Array(N * R), c = new Float64Array(N);
    for (let h = 0; h < H; h++) for (let r = 0; r < R; r++) {
      const o = ((h * this.E + e) * R + r) * K, s2 = sn[r] * sn[r] + x.ma * x.ma;
      for (let k = 0; k < K0; k++) { const m = mu[o + k], v = s2 + (x.mr * m) ** 2, i = h * K0 + k; iv[i * R + r] = 1 / v; miv[i * R + r] = m / v; c[i] += m * m / v + Math.log(v); }
    }
    return { iv, miv, c };
  }
  update(w, e, snr, ns, y) {
    const { iv, miv, c } = this.prep(e, snr, ns, this.K), R = this.R, out = new Float64Array(w.length); let mx = -Infinity;
    for (let i = 0; i < w.length; i++) { let s = c[i]; for (let r = 0; r < R; r++) s += y[r] * (y[r] * iv[i * R + r] - 2 * miv[i * R + r]); out[i] = w[i] - 0.5 * s; if (out[i] > mx) mx = out[i]; }
    for (let i = 0; i < out.length; i++) out[i] -= mx;
    return out;
  }
  // expected information gain (bits per minute) of the experiments in `allowed`, best number of scans for each; the first K0 draws are used
  *rank(w, snr, allowed, rand) {
    const { H, R, K, E, mu } = this, K0 = Math.min(K, Math.max(60, Math.min(300, Math.floor(1200 / this.D.cands.length)))), N = H * K0, lw = new Float64Array(N);
    for (let h = 0; h < H; h++) for (let k = 0; k < K0; k++) lw[h * K0 + k] = w[h * K + k];
    let mx = -Infinity; for (const v of lw) if (v > mx) mx = v;
    const cdf = new Float64Array(N), p0 = new Array(H).fill(0); let t = 0;
    for (let i = 0; i < N; i++) { const v = Math.exp(lw[i] - mx); t += v; cdf[i] = t; p0[(i / K0) | 0] += v; }
    const H0 = entropy(p0.map(v => v / t)), idx = [], z = Float64Array.from({ length: OUTER * R }, () => normal(rand)), lp = new Float64Array(N), y = new Float64Array(R);
    for (let s = 0; s < OUTER; s++) { const u = rand() * t; let lo = 0, hi = N - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (cdf[m] < u) lo = m + 1; else hi = m; } idx.push(lo); }
    for (const e of allowed) {
      let best = null; const x = this.exps[e];
      for (const ns of this.D.ns) {
        const T = this.time(e, ns); if (best && H0 / T * 60 < best.rate) break;      // even perfect information would not pay for more scans
        const { iv, miv, c } = this.prep(e, snr, ns, K0), sn = this.noise(snr, ns); let sum = 0;
        for (let s = 0; s < OUTER; s++) {
          const i = idx[s], h = (i / K0) | 0, k = i - h * K0;
          for (let r = 0; r < R; r++) { const m = mu[((h * E + e) * R + r) * K + k]; y[r] = m + Math.sqrt(sn[r] ** 2 + x.ma ** 2 + (x.mr * m) ** 2) * z[s * R + r]; }
          let top = -Infinity;
          for (let n = 0; n < N; n++) { let q = c[n]; const o = n * R; for (let r = 0; r < R; r++) q += y[r] * (y[r] * iv[o + r] - 2 * miv[o + r]); q = n === i ? -Infinity : lw[n] - 0.5 * q; lp[n] = q; if (q > top) top = q; }
          const p = new Array(H).fill(0); let tt = 0; for (let n = 0; n < N; n++) { const v = Math.exp(lp[n] - top); p[(n / K0) | 0] += v; tt += v; }
          sum += entropy(p.map(v => v / tt));
        }
        const g = H0 - sum / OUTER, row = { e, ns, bits: g, time: T, rate: 60 * g / T }; if (!best || row.rate > best.rate) best = row;
      }
      yield best;
    }
  }
}

// One run. Stage T decides between constitutions with the couplings unknown, stage N between stereoisomers.
class Run {
  constructor(D, T, N, prior) {
    this.D = D; this.S = { T, N }; this.K = D.cons.length; this.prior = prior;
    this.pc = Array(this.K).fill(0); D.cands.forEach((c, i) => this.pc[c.cls] += prior[i]);
    this.within = prior.map((p, i) => this.pc[D.cands[i].cls] ? p / this.pc[D.cands[i].cls] : 0);
    this.steps = []; this.clock = 0; this.enter("T", this.pc);
  }
  enter(stage, p) { this.stage = stage; this.w = this.S[stage].start(p); this.left = this.S[stage].exps.map((_, i) => i); this.n = 0; }
  get p() { return this.expand(this.stage, this.S[this.stage].odds(this.w)); }
  expand(stage, q) { return stage === "T" ? this.D.cands.map((c, i) => q[c.cls] * this.within[i]) : q; }
  byCons(p) { const q = Array(this.K).fill(0); this.D.cands.forEach((c, i) => q[c.cls] += p[i]); return q; }
  toNoesy() { this.enter("N", this.p); }
  // reason to stop the present stage before ranking, or null
  halt() {
    const q = this.S[this.stage].odds(this.w), top = Math.max(...q);
    if (top >= STOP) return "decided"; if (this.clock >= BUDGET_S) return "time"; if (!this.left.length || (this.stage === "T" && this.n >= MAX_TOCSY)) return "menu"; return null;
  }
  record(e, ns, y, snr, rank) {
    const s = this.S[this.stage], before = this.p, wBefore = this.w; this.w = s.update(this.w, e, snr, ns, y); this.clock += s.time(e, ns); this.left = this.left.filter(i => i !== e); this.n++;
    this.steps.push({ stage: this.stage, e, ns, y, snr, rank, before, wBefore, p: this.p, clock: this.clock, time: s.time(e, ns) }); return this.steps.at(-1);
  }
  measure(e, ns, truth, snr, rand) {
    const s = this.S[this.stage], a = this.D.samples[truth][(this.stage === "T" ? 0 : this.S.T.E) + e], sn = s.noise(snr, ns); return a.map((v, r) => v + sn[r] * normal(rand));
  }
}
if (typeof module !== "undefined") module.exports = { unpack, Stage, Run, mulberry32, STOP, MIN_BITS };

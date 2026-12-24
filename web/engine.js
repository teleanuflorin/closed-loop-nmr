// Bayesian experiment design engine (JavaScript port of design_loop.py).
// Spectra come precomputed from Spynach (build_library.py -> export_web_data.py).

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function makeGauss(rand) {
  let spare = null;
  return function () {
    if (spare !== null) { const s = spare; spare = null; return s; }
    let u, v, s;
    do { u = rand() * 2 - 1; v = rand() * 2 - 1; s = u * u + v * v; } while (s >= 1 || s === 0);
    const m = Math.sqrt(-2 * Math.log(s) / s);
    spare = v * m;
    return u * m;
  };
}

function entropyBits(p) {
  let h = 0;
  for (const q of p) if (q > 1e-300) h -= q * Math.log(q);
  return h / Math.LN2;
}

class DesignModel {
  constructor(D) {
    this.D = D;
    this.M = D.mu.length; this.K = D.mu[0].length;
    this.T = D.targets_ppm.length; this.X = D.mix_ms.length; this.B = D.bins_ppm.length;
    this.N = this.M * this.K;
    const { M, K, T, X, B, N } = this;
    // mu[e] : Float64Array(N*B), e = t*X + x ; dist[e] : Float64Array(N*N)
    this.mu = []; this.dist = []; this.truth = [];
    for (let t = 0; t < T; t++) for (let x = 0; x < X; x++) {
      const a = new Float64Array(N * B);
      for (let m = 0; m < M; m++) for (let k = 0; k < K; k++) {
        const row = D.mu[m][k][t][x], off = (m * K + k) * B;
        for (let b = 0; b < B; b++) a[off + b] = row[b];
      }
      this.mu.push(a);
      const d = new Float64Array(N * N);
      for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
        let s = 0;
        for (let b = 0; b < B; b++) { const q = a[i * B + b] - a[j * B + b]; s += q * q; }
        d[i * N + j] = d[j * N + i] = s;
      }
      this.dist.push(d);
    }
    for (let m = 0; m < M; m++) {
      const per = [];
      for (let t = 0; t < T; t++) for (let x = 0; x < X; x++) per.push(Float64Array.from(D.truth[m][t][x]));
      this.truth.push(per);
    }
  }

  expTime(x, ns) {
    const D = this.D;
    return (ns + D.dummy) * (D.d1_s + D.sel_ms / 1000 + D.mix_ms[x] / 1000 + D.aq_s);
  }

  sigma1(snr) { return this.D.sigma1_per_snr1 / snr; }

  initialLogW(priors) {
    const s = priors.reduce((a, b) => a + b, 0);
    const lw = new Float64Array(this.N);
    for (let m = 0; m < this.M; m++) for (let k = 0; k < this.K; k++)
      lw[m * this.K + k] = Math.log(priors[m] / s / this.K);
    return lw;
  }

  candidatePosterior(logW) {
    let mx = -Infinity; for (const v of logW) if (v > mx) mx = v;
    const pm = new Array(this.M).fill(0); let tot = 0;
    for (let n = 0; n < this.N; n++) { const w = Math.exp(logW[n] - mx); pm[Math.floor(n / this.K)] += w; tot += w; }
    return pm.map(v => v / tot);
  }

  // EIG (bits) for every experiment (t, x, ns), nested Monte Carlo with common random numbers
  // and leave-one-out, as eig() in design_loop.py.
  designAll(logW, snr, modelErr, S, rand) {
    const { N, B, T, X, K, M } = this;
    const gauss = makeGauss(rand);
    let mx = -Infinity; for (const v of logW) if (v > mx) mx = v;
    const p = new Float64Array(N); let tot = 0;
    for (let n = 0; n < N; n++) { p[n] = Math.exp(logW[n] - mx); tot += p[n]; }
    const cdf = new Float64Array(N); let c = 0;
    for (let n = 0; n < N; n++) { c += p[n] / tot; cdf[n] = c; }
    const idx = new Int32Array(S);
    for (let s = 0; s < S; s++) {
      const u = rand(); let lo = 0, hi = N - 1;
      while (lo < hi) { const mid = (lo + hi) >> 1; if (cdf[mid] < u) lo = mid + 1; else hi = mid; }
      idx[s] = lo;
    }
    const z = new Float64Array(S * B);
    for (let i = 0; i < z.length; i++) z[i] = gauss();
    const H0 = entropyBits(this.candidatePosterior(logW));
    const s1 = this.sigma1(snr);
    const out = [];
    const zmu = new Float64Array(S * N);
    const lp = new Float64Array(N);
    for (let t = 0; t < T; t++) for (let x = 0; x < X; x++) {
      const e = t * X + x, mu = this.mu[e], dist = this.dist[e];
      for (let s = 0; s < S; s++) for (let n = 0; n < N; n++) {
        let acc = 0; const zo = s * B, mo = n * B;
        for (let b = 0; b < B; b++) acc += z[zo + b] * mu[mo + b];
        zmu[s * N + n] = acc;
      }
      for (const ns of this.D.ns) {
        const sn = s1 / Math.sqrt(ns), v2 = 2 * (sn * sn + modelErr * modelErr);
        let Hsum = 0;
        for (let s = 0; s < S; s++) {
          const i = idx[s];
          let best = -Infinity;
          for (let n = 0; n < N; n++) {
            if (n === i) { lp[n] = -Infinity; continue; }
            const d2 = dist[i * N + n] + 2 * sn * (zmu[s * N + i] - zmu[s * N + n]);
            lp[n] = logW[n] - d2 / v2;
            if (lp[n] > best) best = lp[n];
          }
          const pm = new Array(M).fill(0); let tt = 0;
          for (let n = 0; n < N; n++) { const w = Math.exp(lp[n] - best); pm[Math.floor(n / K)] += w; tt += w; }
          Hsum += entropyBits(pm.map(q => q / tt));
        }
        const eig = Math.max(0, H0 - Hsum / S);
        const time = this.expTime(x, ns);
        out.push({ t, x, ns, eig, time, rate: eig / (time / 60) });
      }
    }
    return out;
  }

  // simulate the measurement from the chosen ground truth and do the Bayesian update
  measure(logW, truthIdx, t, x, ns, snr, modelErr, rand) {
    const { N, B, X } = this, e = t * X + x, mu = this.mu[e];
    const gauss = makeGauss(rand);
    const sn = this.sigma1(snr) / Math.sqrt(ns), v2 = 2 * (sn * sn + modelErr * modelErr);
    const y = new Float64Array(B), tr = this.truth[truthIdx][e];
    for (let b = 0; b < B; b++) y[b] = tr[b] + sn * gauss();
    const nw = new Float64Array(N); let mx = -Infinity;
    for (let n = 0; n < N; n++) {
      let d2 = 0; for (let b = 0; b < B; b++) { const q = y[b] - mu[n * B + b]; d2 += q * q; }
      nw[n] = logW[n] - d2 / v2; if (nw[n] > mx) mx = nw[n];
    }
    for (let n = 0; n < N; n++) nw[n] -= mx;
    return { logW: nw, y };
  }

  // mean predicted spectrum of each candidate for experiment (t, x), weighted by current particle weights
  meanSpectra(logW, t, x) {
    const { M, K, B, X } = this, mu = this.mu[t * X + x];
    const res = [];
    for (let m = 0; m < M; m++) {
      let mx = -Infinity; for (let k = 0; k < K; k++) mx = Math.max(mx, logW[m * K + k]);
      const s = new Float64Array(B); let tot = 0;
      for (let k = 0; k < K; k++) {
        const w = Math.exp(logW[m * K + k] - mx); tot += w;
        for (let b = 0; b < B; b++) s[b] += w * mu[(m * K + k) * B + b];
      }
      res.push(s.map(v => v / tot));
    }
    return res;
  }
}

if (typeof module !== "undefined") module.exports = { DesignModel, mulberry32, entropyBits };

"""Several recordings of one experiment in a session: average, noise, undo, and sessions that do not allow it. python test_recordings.py (about a minute)"""
import contextlib, io, json, os, tempfile
import numpy as np
import real_sample as R

R.KT, R.KN = 200, 200                                                                # few draws: this tests the bookkeeping, not the odds
CASE = os.path.join(R.HERE, "..", "chefnmr2_ten_cases", "cases", "SpecTeach-190", "case.json")


def quiet(*a):
    with contextlib.redirect_stdout(io.StringIO()) as f: R.main(list(a))
    return f.getvalue()


def refused(*a):
    try: quiet(*a)
    except SystemExit as e: return str(e)
    raise AssertionError("not refused")


# average of recordings with a different gain: as good as one long recording
r = np.random.default_rng(0); true = np.array([1.0, .3, .05, .002]); got = []
for _ in range(4000):
    P = [{"y": (g * (true + r.normal(0, .1 / np.sqrt(n), 4))).tolist(), "sigma": [g * .1 / np.sqrt(n)] * 4, "ns": n} for n, g in ((8, 1.0), (32, 5.0))]
    c, f = R.combine(P); y = np.array(c["y"]); got.append(y / (y @ true / (true @ true)))      # the overall scale is free
print("average", np.round(np.mean(got, 0), 4), "scatter", np.round(np.std(got, 0), 4), "stated", round(c["sigma"][3], 4), "one long recording", round(.1 / np.sqrt(40), 4), "scans", c["ns"])
assert c["ns"] == 40 and abs(np.mean(got, 0) - true).max() < .003 and np.allclose(np.std(got, 0)[1:], .1 / np.sqrt(40), rtol=.1) and np.allclose(c["sigma"], .1 / np.sqrt(40), rtol=.3)
c, _ = R.combine([{"y": [1.0, .3], "sigma": [.1, .1], "thermal": [.06, .06], "ns": 8}] * 4)       # what is left of the baseline stays
assert np.allclose(c["sigma"], np.hypot(.03, .08))
c, _ = R.combine([{"y": [1.0, .3, None], "sigma": [.1, .1, None], "ns": 8}, {"y": [2.0, None, .4], "sigma": [.2, None, .2], "ns": 8}])
assert np.allclose(c["y"], [1.0, .3, .2])                                          # a region that only one recording covers

with tempfile.TemporaryDirectory() as d:
    s = f"{d}/new"; quiet("init", s, CASE, "--snr", "100"); S = R.load(s); L = S["lib"]["tocsy"]; T = [x for x in dict.fromkeys(e.target for e in L.exps) if L.region_of[x] not in S["mask"]][:2]; pk = [S["case"]["measured_peaks"][t]["ppm"] for t in T]
    def table(name, t, noise, gain=1.0):
        f = f"{d}/{name}.csv"; y = .05 + 1.0 * (np.arange(len(S["regions"])) == L.region_of[t]) + noise * r.standard_normal(len(S["regions"]))
        np.savetxt(f, np.c_[[np.mean(q) for q in S["regions"]], gain * y, np.full(len(y), gain * noise)], delimiter=","); return f
    A, B, C, E = table("a", T[0], .02), table("b", T[1], .02), table("c", T[0], .01, 3.0), table("e", T[0], .01)
    add = lambda s, f, i: quiet("add", s, f, "--kind", "tocsy", "--ppm", str(pk[i]), "--mix", "40", "--workers", "4"); spectra = lambda s: json.load(open(f"{s}/session.json"))["spectra"]
    H = []
    for f, i in ((A, 0), (B, 1), (C, 0), (E, 0)): H.append(spectra(s)); add(s, f, i)
    X = spectra(s); assert [(x["target"], len(R.recordings(x))) for x in X] == [(T[1], 1), (T[0], 3)] and X[1]["sigma"][0] < .01
    assert "already in the session" in refused("add", s, E, "--kind", "tocsy", "--ppm", str(pk[0]), "--mix", "40")
    key = lambda X: [(x["target"], x["y"], x["sigma"]) for x in X]
    for h in H[::-1]: quiet("undo", s); assert key(spectra(s)) == key(h), "undo does not give the earlier session back"
    quiet("undo", s)                                                                 # nothing left to undo
    for how in ("flag", "old session"):
        q = f"{d}/{how[:3]}"; quiet("init", q, CASE, "--snr", "100", *(["--no-add-scans"] if how == "flag" else []))
        if how != "flag": J = json.load(open(f"{q}/session.json")); del J["add_scans"]; json.dump(J, open(f"{q}/session.json", "w"))
        add(q, A, 0); assert "already in the session" in refused("add", q, C, "--kind", "tocsy", "--ppm", str(pk[0]), "--mix", "40")
print("session: average, repeated file, undo, sessions without added scans: as expected")

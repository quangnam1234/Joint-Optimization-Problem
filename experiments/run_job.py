"""Run ONE simulation point (scenario, P/Q algorithm, A algorithm, Pmax, E0, D)
and write results/raw/<job_id>.json atomically. Never overwrites a finished job."""
import argparse, json, os, sys, time, hashlib, platform
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "src")]
import numpy as np
from config.params import DEFAULT
from uavdc.scenarios import get_scenario
from uavdc.japq import japq


def job_id(a):
    return (f"{a.scenario}__{a.pq}__{a.amethod}__P{a.pmax:g}dBm__E{a.E0:g}J__D{a.D/1e6:g}Mb"
            + ("" if a.eq42_sign < 0 else "__eq42printed"))


def src_hash():
    h = hashlib.sha256()
    for d in ("config", "src/uavdc"):
        for f in sorted(os.listdir(os.path.join(ROOT, d))):
            if f.endswith(".py"):
                h.update(open(os.path.join(ROOT, d, f), "rb").read())
    return h.hexdigest()[:16]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True)
    ap.add_argument("--pq", required=True, choices=["pspsca", "aqsca", "seqps", "altpq"])
    ap.add_argument("--amethod", default="cutting_plane", choices=["cutting_plane", "relaxation"])
    ap.add_argument("--pmax", type=float, required=True)
    ap.add_argument("--E0", type=float, default=DEFAULT.E0)
    ap.add_argument("--D", type=float, default=DEFAULT.D)
    ap.add_argument("--eq42_sign", type=float, default=-1.0)
    ap.add_argument("--outdir", default=os.path.join(ROOT, "results", "raw"))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    jid = job_id(a)
    out = os.path.join(a.outdir, jid + ".json")
    if os.path.exists(out):
        print("exists, skip:", out); return
    prm = DEFAULT.with_(Pmax_dBm=a.pmax, E0=a.E0, D=a.D)
    W, s, e = get_scenario(a.scenario)
    log = lambda msg: print(time.strftime("%H:%M:%S"), msg, flush=True)
    log(f"START {jid}")
    res = japq(prm, W, s, e, pq=a.pq, a_method=a.amethod, log=log, eq42_sign=a.eq42_sign)
    res.update({"job_id": jid, "args": vars(a), "params": prm.__dict__, "sensors": W.tolist(),
                "start": s.tolist(), "end": e.tolist(), "src_hash": src_hash(),
                "host": platform.node(), "finished": time.strftime("%Y-%m-%d %H:%M:%S")})
    tmp = out + ".tmp"
    with open(tmp, "w") as f:
        json.dump(res, f, indent=1, default=float)
    os.replace(tmp, out)
    log(f"DONE {jid} E={res['E']:.3f} J feasible={res['feasible']} runtime={res['runtime_s']:.1f}s")


if __name__ == "__main__":
    main()

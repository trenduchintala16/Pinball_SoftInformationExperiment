"""Phase 7 shared helpers: paths, local loaders for the Willow Hugging Face snapshot, synthetic rungs
(built with the benchmark repository's own code, used as a library), atomic JSON, small statistics.

The benchmark repository (~/sim2real-decoder-benchmark) is never modified. Its `fit` rung needs the
`NoiseModel` class from NVIDIA/Ising-Decoding (code only, no weights), cloned at the commit the
benchmark pins into real_data/data/third_party/ and found through ISING_DECODING_ROOT."""
import gzip, json, os, sys, time, zlib
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "real_data", "data")
HF = os.path.join(DATA, "willow_hf")
ART = os.path.join(ROOT, "artifacts", "phase7")
PLOTS = os.path.join(ART, "plots")
BENCH = os.environ.get("SIM2REAL_ROOT", "/data/tara/sim2real-decoder-benchmark")
os.environ.setdefault("ISING_DECODING_ROOT", os.path.join(DATA, "third_party", "Ising-Decoding"))
if os.path.join(BENCH, "src") not in sys.path:
    sys.path.insert(0, os.path.join(BENCH, "src"))

import stim  # noqa: E402

RUNGS = ("uniform", "si1000", "fit", "syndrome")
UNIFORM_P = 2e-3      # the benchmark's default for the uniform rung (slurm/eval_synth.sbatch SYNTH_P)
BASE_SEED = 1234      # the benchmark's default base seed
ROUNDS_ALL = (1, 10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250)
ROUNDS_LER = (10, 13, 30)
_T0 = time.time()


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')} +{time.time() - _T0:6.0f}s] {msg}", flush=True)


def _jsonable(x):
    if isinstance(x, (np.integer,)): return int(x)
    if isinstance(x, (np.floating,)): return float(x)
    if isinstance(x, np.bool_): return bool(x)
    if isinstance(x, np.ndarray): return x.tolist()
    raise TypeError(type(x))


def atomic_write_json(fn, obj):
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=_jsonable)
    os.replace(tmp, fn)


def load_json(fn):
    with open(fn) as f:
        return json.load(f)


def stem(d, patch, basis, rounds):
    return f"d{d}_at_{patch}__{basis}__r{rounds:03d}"


def all_configs():
    """Every (d, patch, basis, rounds) in the local snapshot, sorted."""
    import re
    out = []
    for fn in os.listdir(os.path.join(HF, "data")):
        m = re.match(r"^d(\d+)_at_(.+)__([XZ])__r(\d+)\.parquet$", fn)
        if m: out.append((int(m.group(1)), m.group(2), m.group(3), int(m.group(4))))
    return sorted(out)


def load_circuit(d, patch, basis, rounds, noisy=False):
    suf = ".si1000_noisy.stim" if noisy else ".stim"
    return stim.Circuit.from_file(os.path.join(HF, "circuits", stem(d, patch, basis, rounds) + suf))


def load_dem(d, patch, basis, rounds, kind="si1000"):
    """Shipped prior: kind 'si1000' or 'rl' (Google's RL-tuned prior)."""
    with gzip.open(os.path.join(HF, "dems", stem(d, patch, basis, rounds) + f".{kind}.dem.gz"), "rt") as f:
        return stim.DetectorErrorModel(f.read())


def load_real(d, patch, basis, rounds):
    """(detectors (shots, n_det) bool, observable (shots,) bool) from the parquet shard, using the
    benchmark's own column decoder."""
    import pyarrow.parquet as pq
    from ising_sim2real.ingest.hf import _columns_to_numpy
    det, obs = _columns_to_numpy(pq.read_table(os.path.join(HF, "data", stem(d, patch, basis, rounds) + ".parquet")))
    return det, obs[:, 0]


def rung_dem(rung, d, patch, basis, rounds, real_det=None):
    """The DEM a rung samples from, built by the benchmark's build_rung_dem."""
    from ising_sim2real.ingest.synthetic import build_rung_dem
    from ising_sim2real.ingest.willow import patch_key
    si = load_dem(d, patch, basis, rounds, "si1000")
    if rung in ("si1000", "uniform"):
        return build_rung_dem(rung, si, UNIFORM_P)
    if rung == "syndrome":
        if real_det is None: real_det = load_real(d, patch, basis, rounds)[0]
        return build_rung_dem(rung, si, UNIFORM_P, detection_events=real_det)
    if rung == "fit":
        return build_rung_dem(rung, si, UNIFORM_P, patch=patch_key(d, patch),
                              circuit_noisy_template=load_circuit(d, patch, basis, rounds, noisy=True))
    raise ValueError(rung)


def sample_rung(rung, d, patch, basis, rounds, shots=50_000, real_det=None):
    """(detectors, observable, dem) sampled exactly as the benchmark's sample_config does
    (same DEM, same per-configuration seed rule), but from local files and with `shots` shots."""
    from ising_sim2real.ingest.synthetic import _seed_for
    from ising_sim2real.ingest.willow import WillowConfig
    dem = rung_dem(rung, d, patch, basis, rounds, real_det)
    cfg = WillowConfig(distance=d, basis=basis, rounds=rounds, orientation=patch)
    det, obs, _ = dem.compile_sampler(seed=_seed_for(cfg, BASE_SEED)).sample(shots=shots)
    return det.astype(bool), obs[:, 0].astype(bool), dem


def wilson(k, n, z=1.96):
    if n == 0: return [float("nan")] * 3
    p = k / n; den = 1 + z * z / n; c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [p, c - h, c + h]


def ler_per_cycle(ler, rounds):
    """The benchmark's definition: (1 - (1 - 2 ler)^(1/rounds)) / 2."""
    ler = np.asarray(ler, float)
    return (1 - np.sign(1 - 2 * ler) * np.abs(1 - 2 * ler) ** (1.0 / rounds)) / 2


def stable_seed(*parts):
    return zlib.crc32(repr(parts).encode()) & 0x7FFFFFFF

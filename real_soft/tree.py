"""Phase 8 A: dump the HDF5 tree (shapes, dtypes, attributes) of every .h5 file to artifacts/phase8/A/tree_<file>.txt."""
import h5py, os, sys, glob
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/artifacts/phase8/A", exist_ok=True)
def short(v):
    s = repr(v)
    return s if len(s) < 300 else s[:300] + f"... <{len(s)} chars>"
for p in sorted(glob.glob(f"{ROOT}/real_soft/data/*.h5")):
    lines = []
    with h5py.File(p, "r") as f:
        def visit(name, obj):
            d = name.count("/")
            if isinstance(obj, h5py.Dataset):
                lines.append(f"{'  '*d}{name.split('/')[-1]}  shape={obj.shape} dtype={obj.dtype}")
            else:
                lines.append(f"{'  '*d}{name.split('/')[-1]}/")
            for k, v in obj.attrs.items():
                lines.append(f"{'  '*(d+1)}@{k} = {short(v)}")
        for k, v in f.attrs.items():
            lines.append(f"@{k} = {short(v)}")
        f.visititems(visit)
    out = f"{ROOT}/artifacts/phase8/A/tree_{os.path.basename(p)}.txt"
    open(out, "w").write("\n".join(lines) + "\n")
    print(out, len(lines))

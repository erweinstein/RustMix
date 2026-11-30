# Runs every example .inp (Manual "m" and Primer) through the matching SuperMix engine; one folder per run.
import os, re, shutil, subprocess, sys, glob
SRC = "/home/claude/supermix/src"; RUN = "/home/claude/supermix/run/examples"
sets = {"m": "cca1a4b3-SuperMix_all_examples_m", "p": "e54b843b-SuperMix_all_examples-3"}
for tag, d in sets.items():
    for inp in sorted(glob.glob(f"{SRC}/{d}/*/*.inp")):
        txt = open(inp, encoding="latin-1").read()
        model = re.search(r"Model\s*=\s*(\w+)", txt).group(1).lower()
        eng = "mixregb" if model == "continuous" else "mixrega"
        m = re.search(r"DataFile\s*=\s*([^;]+);", txt); dat = m.group(1).strip().split("\\")[-1]
        name = os.path.splitext(os.path.basename(inp))[0]
        wd = f"{RUN}/{tag}_{os.path.basename(os.path.dirname(inp))}_{name}"
        os.makedirs(wd, exist_ok=True)
        open(f"{wd}/{name}.inp", "w", encoding="latin-1").write(txt.replace(m.group(1), dat))
        cands = [p for p in glob.glob(f"{os.path.dirname(inp)}/*") if os.path.basename(p).lower() == dat.lower()]
        if not cands: print("NO DATA", inp, dat); continue
        shutil.copy(cands[0], f"{wd}/{dat}")
        r = subprocess.run(["/home/claude/supermix/sm-batch.sh", eng, wd, f"{name}.inp", f"{name}.out"], capture_output=True, text=True)
        print(tag, name, eng, model, "rc", r.returncode, "outsize", os.path.getsize(f"{wd}/{name}.out") if os.path.exists(f"{wd}/{name}.out") else None)

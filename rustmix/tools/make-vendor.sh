#!/bin/sh
# Rebuild src/rust/vendor.tar.xz (developer use; not run at install).
# cargo vendor copies every crate any platform could need. windows-sys is reached only through
# gemm-common -> sysctl (macOS/BSD only) -> walkdir -> same-file -> winapi-util (Windows only),
# a path no real target compiles, so it is replaced by a stub that keeps its manifest
# (cargo needs it to resolve the lock file) and drops its 19 MB of bindings.
set -e
cd "$(dirname "$0")/../src/rust"
rm -rf vendor
cargo vendor --locked vendor > /dev/null
python3 - <<'PY'
import json, os, shutil
for crate in ["windows-sys"]:
    d = os.path.join("vendor", crate)
    keep = {"Cargo.toml", "license-mit", "license-apache-2.0"}
    for f in os.listdir(d):
        if f not in keep and not f.startswith(".cargo"):
            p = os.path.join(d, f)
            shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    os.makedirs(os.path.join(d, "src"))
    open(os.path.join(d, "src", "lib.rs"), "w").write("// stub: not compiled on any supported target (see tools/make-vendor.sh)\n")
    ck = json.load(open(os.path.join(d, ".cargo-checksum.json")))
    ck["files"] = {k: v for k, v in ck["files"].items() if k in keep}
    json.dump(ck, open(os.path.join(d, ".cargo-checksum.json"), "w"))
PY
tar -cJf vendor.tar.xz vendor
rm -rf vendor
ls -l vendor.tar.xz

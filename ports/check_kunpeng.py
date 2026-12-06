"""Cross-compile and statically analyze the same CPU kernels for a Kunpeng 920-class target."""

import argparse
import hashlib
import importlib.util
import json
import re
import shlex
import subprocess
import tempfile
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    return subprocess.run(args, text=True, capture_output=True, check=True)


def check(zig, archive):
    tmol = Path(importlib.util.find_spec("tmol").origin).resolve().parents[1]
    flags = [
        "-target",
        "aarch64-linux-gnu",
        "-mcpu=tsv110",
        "-std=c++17",
        "-O3",
        "-fPIC",
        "-I" + str(tmol),
        "-I" + str(tmol / "tmol/extern"),
    ]
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for file, lib, symbol in [
            ("direct.cpp", "direct_cpu", "direct"),
            ("selected_fp64.cpp", "review_cpu", "selected_fp64"),
        ]:
            src = ROOT / "native" / file
            obj = tmp / (lib + ".o")
            so = tmp / (lib + ".so")
            trace = run(
                zig, "c++", *flags, "-###", "-c", str(src), "-o", str(obj)
            ).stderr
            argv = next(shlex.split(s) for s in trace.splitlines() if '"-cc1"' in s)
            front = argv[argv.index("-cc1") + 1 :]
            front.remove("-emit-obj")
            o = front.index("-o")
            del front[o : o + 2]
            run(zig, "clang", "-cc1", "-fsyntax-only", *front)
            analyzed = run(
                zig,
                "clang",
                "-cc1",
                "-analyze",
                "-analyzer-checker=core,unix",
                "-analyzer-output=text",
                *front,
            )
            if re.search(r"(warning|error):", analyzed.stderr):
                raise RuntimeError(analyzed.stderr)
            run(zig, "c++", *flags, "-c", str(src), "-o", str(obj))
            run(
                zig,
                "cc",
                "-target",
                "aarch64-linux-gnu",
                "-mcpu=tsv110",
                "-shared",
                "-Wl,-z,defs",
                str(obj),
                "-lm",
                "-o",
                str(so),
            )
            elf = run("readelf", "-h", str(so)).stdout
            sym = run("readelf", "--dyn-syms", "--wide", str(so)).stdout
            if not all(
                tag in elf for tag in ("DYN", "AArch64", "ELF64")
            ) or not re.search(r"GLOBAL\s+DEFAULT\s+\d+\s+" + symbol + r"\b", sym):
                raise RuntimeError("bad target or ABI")
            deps = re.findall(
                r"Shared library: \[(.*?)\]", run("readelf", "-d", str(so)).stdout
            )
            rows.append(
                dict(
                    library=so.name,
                    symbol=symbol,
                    sha256=hashlib.sha256(so.read_bytes()).hexdigest(),
                    dependencies=deps,
                    syntax=True,
                    static_analyzer="core,unix passed",
                    link="no unresolved link references",
                )
            )
        result = dict(
            compiler="Zig " + run(zig, "version").stdout.strip(),
            target="aarch64-linux-gnu",
            cpu="tsv110",
            format="ELF64 AArch64 shared library",
            executed=False,
            libraries=rows,
        )
        archive.parent.mkdir(parents=True, exist_ok=True)
        with ZipFile(archive, "w", ZIP_DEFLATED) as z:
            for row in rows:
                z.write(tmp / row["library"], row["library"])
            for file in [
                "LICENSE",
                "licenses/LICENSE.tmol",
                "ports/check_kunpeng.py",
                "native/direct.cpp",
                "native/contact.hh",
                "native/selected_fp64.cpp",
                "ports/README.md",
            ]:
                z.write(ROOT / file, file)
            z.writestr("static-check.json", json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zig", default="zig")
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.write_text(json.dumps(check(a.zig, a.archive), indent=2) + "\n")

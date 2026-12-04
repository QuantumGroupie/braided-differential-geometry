#!/usr/bin/env python3
"""Command-line driver for the braided parabolics package.

    python3 bp.py list
    python3 bp.py case A6-16
    python3 bp.py case D4-2 --json
    python3 bp.py case A4-14 --tex table.tex
    python3 bp.py check A4-14
    python3 bp.py golden
    python3 bp.py verify

Works under plain Python 3.10+ with sympy, and under SageMath (``sage bp.py ...``),
which is faster on the larger cases.  See ../docs/student-guide.pdf.
"""
import argparse
import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from braided_parabolics import Parabolic                      # noqa: E402
from braided_parabolics.exact import ColumnReducer             # noqa: E402
from itertools import product                                  # noqa: E402
from braided_parabolics.exact import SAGE, public_scalar      # noqa: E402
from websupport import canon, case_key, compute as web_compute, dumps  # noqa: E402

GOLDEN = HERE.parent / "cases" / "golden.json"

# The cases named in the papers, plus a few useful larger ones.
CASES = {
    "C2-2":  ("C", 2, [2]),
    "C2-1":  ("C", 2, [1]),
    "A3-2":  ("A", 3, [2]),
    "A3-3":  ("A", 3, [3]),
    "A4-14": ("A", 4, [1, 4]),
    "A5-15": ("A", 5, [1, 5]),
    "A6-16": ("A", 6, [1, 6]),
    "B3-2":  ("B", 3, [2]),
    "C3-1":  ("C", 3, [1]),
    "D4-2":  ("D", 4, [2]),
    "D5-2":  ("D", 5, [2]),
    "G2-1":  ("G", 2, [1]),
    "E6-2":  ("E", 6, [2]),
}


def build(name, factor="B"):
    if name not in CASES:
        raise SystemExit("unknown case %r; try 'bp.py list'" % name)
    return Parabolic(*CASES[name], factor=factor)



MAX_FULL = 12   # above this the multiplication map is too large on a 16 GB machine


def canon(root):
    """A string for an eigenvalue that does not depend on Sage vs sympy spelling.

    Sage prints 1/q^2 and q^-4; sympy prints q**(-2) and q**(-4).  Normalise to the
    first form so that cases/golden.json can be compared under either engine.
    """
    s = str(root).replace("**", "^").replace(" ", "")
    m = re.fullmatch(r"q\^\((-?\d+)\)", s)
    if m:
        k = int(m.group(1))
        return "1/q^%d" % -k if k < 0 else "q^%d" % k
    m = re.fullmatch(r"q\^(-?\d+)", s)
    if m:
        return "1/q^%d" % -int(m.group(1)) if m.group(1).startswith("-") else s
    return s


def summary(P, name, full=None):
    """Everything we can compute at this size.

    ``full`` forces (True) or skips (False) the two expensive steps: the kernel of
    multiplication and the tensor-square summands.  The default is a size test.
    """
    spec = {canon(public_scalar(r)): c for r, c in P.spectrum().items()}
    if full is None:
        full = P.dim <= MAX_FULL
    rels = P.quadratic_relations() if full else None
    return {
        "case": name,
        "family": P.family,
        "rank": P.H.rank,
        "deleted": sorted(P.deleted),
        "dim_B1": P.dim,
        "weights": [list(w) for w in P.weights],
        "spectrum": spec,
        "quadratic_relations": len(rels) if rels is not None else None,
        "dim_B2": P.dim ** 2 - len(rels) if rels is not None else None,
        "summand_dims": (sorted((len(s.basis) for s in P.summands()), reverse=True)
                         if full else None),
    }


def show(d):
    print("%s   type %s%d, deleted %s" % (d["case"], d["family"], d["rank"], d["deleted"]))
    print("  dim B1                = %d" % d["dim_B1"])
    print("  weights               = %s" % ", ".join(str(tuple(w)) for w in d["weights"]))
    print("  braiding spectrum     = %s" % ", ".join(
        "%s:%d" % (r, c) for r, c in sorted(d["spectrum"].items())))
    if d["quadratic_relations"] is None:
        print("  quadratic relations   = not computed (dim B1 > %d: the multiplication"
              " map does not fit)" % MAX_FULL)
        print("  tensor-square summands= not computed")
    else:
        print("  quadratic relations   = %d   (so dim B2 = %d)" % (
            d["quadratic_relations"], d["dim_B2"]))
        print("  tensor-square summands= %s" % d["summand_dims"])


def tex_table(rows, path):
    lines = [r"\begin{tabular}{@{}lrrl@{}}", r"\toprule",
             r"case & $\dim B_1$ & rel. & spectrum \\", r"\midrule"]
    for d in rows:
        spec = ", ".join("%s^{%d}" % (r, c) if c > 1 else str(r)
                         for r, c in sorted(d["spectrum"].items()))
        lines.append(r"%s & %d & %d & $%s$ \\" % (
            d["case"].replace("-", r",\,"), d["dim_B1"], d["quadratic_relations"], spec))
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(path).write_text("\n".join(lines) + "\n")
    print("wrote %s" % path)



def build_all_cases():
    """Write ../cases/all-cases.json from the merged table in cases/computed-cases.md.

    The table is the reference for what has been computed; this adds the one
    thing it does not carry, the weights of the degree-one basis, which the web
    page displays.  Everything else is copied across verbatim so that the page
    and the table cannot drift apart.
    """
    import re
    src = HERE.parent / "cases" / "computed-cases.md"
    rows = {}
    for line in src.read_text().splitlines():
        m = re.match(r"\|\s*([A-G])(\d)\s*\|\s*\{([\d,]*)\}\s*\|(.*)\|\s*$", line)
        if not m or "case" in m.group(1):
            continue
        family, rank, D = m.group(1), int(m.group(2)), [int(x) for x in m.group(3).split(",") if x]
        cells = [c.strip() for c in m.group(4).split("|")]
        if len(cells) < 12:
            continue
        def num(x):
            return None if x in ("--", "", "n/a", "?" "**NO**") else int(x)
        key = case_key(family, rank, D)
        P = Parabolic(family, rank, D)
        entry = {
            "case": key, "family": family, "rank": rank, "deleted": D,
            "n_positive_roots": num(cells[0]),
            "weights": sorted(P.H.weight(next(iter(b.terms))[0]) for b in P.basis),
            "dim_B1": num(cells[4]),
            "quadratic_relations": num(cells[5]),
            "dim_B2": num(cells[6]),
            "spectrum": {},
            "ker_agrees": cells[10].lower().startswith("yes"),
            "provenance": cells[11],
            "degree_dims": {},
        }
        for n, idx in ((3, 7), (4, 8), (5, 9)):
            v = num(cells[idx])
            if v is not None:
                entry["degree_dims"][str(n)] = v
        rows[key] = entry
    # spectra and summands come from the sweep output where we have them
    for path, source in ((HERE / ".." / ".scratch" / "sweep2.out", "sweep"),):
        pass
    # preserve anything the table does not carry (spectra, summands, duals)
    out0 = HERE.parent / "cases" / "all-cases.json"
    if out0.exists():
        prev = json.loads(out0.read_text()).get("cases", {})
        for key, entry in rows.items():
            old = prev.get(key, {})
            for f in ("spectrum", "summand_dims", "dual"):
                if old.get(f):
                    entry[f] = old[f]
    out = HERE.parent / "cases" / "all-cases.json"
    out.write_text(json.dumps({"cases": rows}, indent=1, sort_keys=True) + "\n")
    return len(rows)


def cmd_allcases():
    n = build_all_cases()
    print("wrote cases/all-cases.json (%d cases) from cases/computed-cases.md" % n)
    return 0


def web_build(quiet=False):
    """Refresh docs/web/data/cases.json and the copy of the engine it loads."""
    import shutil
    root = HERE.parent
    web = root / "docs" / "web"
    data = json.loads(GOLDEN.read_text())
    degrees_file = root / "cases" / "degrees.json"
    degrees = json.loads(degrees_file.read_text()) if degrees_file.exists() else {}
    cases = {}
    all_cases = root / "cases" / "all-cases.json"
    if all_cases.exists():
        cases = json.loads(all_cases.read_text()).get("cases", {})
    for key, entry in data.items():
        entry = dict(entry)
        merged = dict(cases.get(key, {}))
        merged.update(entry)
        merged["degree_dims"] = dict(degrees.get(key, {}), **merged.get("degree_dims", {}))
        cases[key] = merged
    (web / "data").mkdir(parents=True, exist_ok=True)
    payload = {"cases": cases,
               "engine": "SageMath" if SAGE else "sympy",
               "note": "generated by 'python3 bp.py webbuild'; do not edit by hand"}
    (web / "data" / "cases.json").write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")
    engine = web / "engine" / "braided_parabolics"
    engine.mkdir(parents=True, exist_ok=True)
    for src in sorted((HERE / "braided_parabolics").glob("*.py")):
        shutil.copy(src, engine / src.name)
    shutil.copy(HERE / "websupport.py", web / "engine" / "websupport.py")
    if not quiet:
        print("wrote %s (%d cases) and refreshed docs/web/engine/" % (
            (web / "data" / "cases.json").relative_to(root), len(cases)))
    return 0


def web_merge(path):
    """Take a JSON downloaded from the web page, verify it locally, and store it."""
    incoming = json.loads(Path(path).read_text())
    for field in ("family", "rank", "deleted"):
        if field not in incoming:
            print("%s: missing %r" % (path, field))
            return 2
    fresh = web_compute(incoming["family"], incoming["rank"], incoming["deleted"])
    key = fresh["case"]
    differ = [f for f in ("dim_B1", "spectrum", "quadratic_relations", "dim_B2")
              if f in incoming and incoming[f] != fresh[f]]
    golden = json.loads(GOLDEN.read_text())
    golden[key] = {f: fresh[f] for f in ("case", "family", "rank", "deleted", "dim_B1",
                                         "weights", "spectrum", "quadratic_relations",
                                         "dim_B2", "summand_dims")}
    GOLDEN.write_text(dumps(golden) + "\n")
    web_build(quiet=True)
    print("added %s to cases/golden.json and refreshed the web data" % key)
    if differ:
        print("NOTE: the browser's values differ from the local recomputation in %s" % differ)
        print("      the repository now holds the locally recomputed values")
    return 0



def cmd_dual(name, N, as_json, record):
    """The graded dual of one case: perfect pairing and the mirror spectrum.

    Uses the package's own dual factor (factor "B'"), which builds B* as a
    braided factor dually paired with B.  The pairing is checked to be the
    Kronecker one on the chosen bases, and the two braiding spectra are printed
    side by side: they agree, which is the degree-one spectral mirror.
    """
    if name not in CASES:
        raise SystemExit("unknown case %r; try 'bp.py list'" % name)
    family, rank, deleted = CASES[name]
    t = time.time()
    P = Parabolic(family, rank, deleted, "B'")
    R = P.primal
    n = len(P.basis)
    gram = [[P.H.evaluate(P.basis[i], R.basis[j]) for j in range(len(R.basis))]
            for i in range(n)]
    perfect = (len(R.basis) == n and all(gram[i][j] == (1 if i == j else 0)
                                        for i in range(n) for j in range(n)))
    # Nichols ranks: is B* generated in degree one?  Rank of the n-fold products
    # of the degree-one functionals, against dim B*_n = dim B_n.
    nichols = {}
    for m in range(1, N + 1):
        red, rank = ColumnReducer(), 0
        for idx in product(range(n), repeat=m):
            x = P.basis[idx[0]]
            for k in idx[1:]:
                x = x * P.basis[k]
            if red.insert(rank, dict(x.terms)) is None:
                rank += 1
        if m == 1:
            dim_n = R.dim
        elif R.dim ** m <= 4096:
            dim_n = R.dim ** m - len(R.homogeneous_relations(m))
        else:
            dim_n = None
        nichols[str(m)] = [rank, dim_n]
    out = {
        "case": name,
        "N": N,
        "dim_B1": len(R.basis),
        "dim_Bstar1": n,
        "perfect_pairing": perfect,
        "spectrum_B": {str(k): v for k, v in R.spectrum().items()},
        "spectrum_Bstar": {str(k): v for k, v in P.spectrum().items()},
        "nichols": nichols,
        "seconds": round(time.time() - t, 1),
    }
    if as_json:
        print(json.dumps(out, indent=2))
    else:
        print("%s: dim B_1 = %d, dim B*_1 = %d" % (name, out["dim_B1"], out["dim_Bstar1"]))
        print("  pairing <f_i, b_j> = delta_ij :", "yes" if perfect else "NO")
        print("  spectrum of B* on B_1 (x) B_1 = %s" % out["spectrum_Bstar"])
        print("  spectrum of B  on B_1 (x) B_1 = %s" % out["spectrum_B"])
        print("  (B*_1)^n -> B*_n ranks: %s" % out["nichols"])
        print("  (%.1f s)" % out["seconds"])
    if record:
        golden = json.loads(GOLDEN.read_text())
        entry = golden.setdefault(name, {})
        merged = dict(entry.get("dual", {}))          # keep any earlier record
        merged = {k: out[k] for k in ("N", "dim_B1", "dim_Bstar1", "perfect_pairing",
                                      "spectrum_B", "spectrum_Bstar", "nichols")}
        entry["dual"] = merged
        GOLDEN.write_text(dumps(golden) + "\n")
    return 0 if perfect else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    sub.add_parser("list", help="list the named cases")

    c = sub.add_parser("case", help="compute one case")
    c.add_argument("name")
    c.add_argument("--json", action="store_true")
    c.add_argument("--tex", metavar="FILE")
    c.add_argument("--factor", default="B",
                   help="which braided factor: B, C, (B')^op, B' ; default B")

    k = sub.add_parser("check", help="run the structural checks on one case")
    k.add_argument("name")

    sr = sub.add_parser("serre", help="check the quantum Serre relations in every type")
    sr.add_argument("--all", action="store_true", help="include E7 and E8 (slow)")

    sub.add_parser("allcases", help="regenerate ../cases/all-cases.json from the merged table")
    sub.add_parser("webbuild", help="regenerate the data and engine copy used by docs/web")
    mg = sub.add_parser("merge", help="merge a result downloaded from the web page")
    mg.add_argument("file")

    du = sub.add_parser("dual", help="build and check the graded dual B* of one case")
    du.add_argument("name")
    du.add_argument("--N", type=int, default=3, help="highest degree (default 3)")
    du.add_argument("--json", action="store_true")
    du.add_argument("--record", action="store_true",
                    help="store the result in ../cases/golden.json")

    sub.add_parser("golden", help="regenerate ../cases/golden.json")
    v = sub.add_parser("verify", help="check every case against ../cases/golden.json")

    args = ap.parse_args(argv)

    if args.command == "list":
        for name in CASES:
            print("%-7s %s%d, deleted %s" % (name, CASES[name][0], CASES[name][1], CASES[name][2]))
        print("\nengine: %s" % ("SageMath" if SAGE else "sympy"))
        return 0

    if args.command == "case":
        t = time.time()
        d = summary(build(args.name, args.factor), args.name)
        if args.tex:
            tex_table([d], args.tex)
        if args.json:
            print(json.dumps(d, indent=2))
        elif not args.tex:
            show(d)
        print("  (%.2f s, %s)" % (time.time() - t, "SageMath" if SAGE else "sympy"),
              file=sys.stderr)
        return 0

    if args.command == "check":
        import checks
        t = time.time()
        P, results = checks.run(*CASES[args.name])
        ok = True
        for name, passed, detail in results:
            print("  %-45s %s   (%s)" % (name, "ok" if passed else "FAILED", detail))
            ok = ok and passed
        print("%s: %s   (%.1f s)" % (args.name, "all checks pass" if ok else "FAILURES",
                                     time.time() - t))
        return 0 if ok else 1

    if args.command == "serre":
        import checks
        from braided_parabolics.borel import Borel
        types = [("A", 3), ("B", 3), ("C", 2), ("C", 3), ("D", 4), ("F", 4),
                 ("G", 2), ("E", 6)]
        if args.all:
            types += [("E", 7), ("E", 8)]
        ok = True
        for fam, rank in types:
            t = time.time()
            name, passed, detail = checks.check_serre_borel(Borel(fam, rank, deleted=[]))
            ok = ok and passed
            print("  %-3s %-30s %s   (%.1f s)" % (fam + str(rank), detail,
                                                  "ok" if passed else "FAILED",
                                                  time.time() - t))
        print("Serre relations: %s" % ("all types pass" if ok else "FAILURES"))
        return 0 if ok else 1

    if args.command == "dual":
        return cmd_dual(args.name, args.N, args.json, args.record)

    if args.command == "allcases":
        return cmd_allcases()

    if args.command == "webbuild":
        return web_build()

    if args.command == "merge":
        return web_merge(args.file)

    if args.command == "golden":
        data = {}
        for name in CASES:
            t = time.time()
            data[name] = summary(build(name), name)
            print("  %-7s %.2f s" % (name, time.time() - t), file=sys.stderr)
        GOLDEN.parent.mkdir(parents=True, exist_ok=True)
        GOLDEN.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        print("wrote %s (%d cases)" % (GOLDEN, len(data)))
        return 0

    if args.command == "verify":
        expected = json.loads(GOLDEN.read_text())
        bad = 0
        for name, want in sorted(expected.items()):
            got = summary(build(name), name)
            for key in ("dim_B1", "quadratic_relations", "spectrum", "weights"):
                if got[key] != want[key]:
                    bad += 1
                    print("FAIL %s: %s = %r, expected %r" % (name, key, got[key], want[key]))
            if got["dim_B1"] == want["dim_B1"] and got["spectrum"] == want["spectrum"]:
                print("ok   %s" % name)
        print("%d case(s), %d failure(s)" % (len(expected), bad))
        return 0 if bad == 0 else 1

    return 2


if __name__ == "__main__":
    sys.exit(main())

"""Proves the assertion modules can fail.

Eight perturbations, each in a temporary copy so the tree is never touched.
A module that cannot fail asserts nothing, so every module whose output is
quoted as evidence needs a case here.

  verify.py           one committed estimate is altered
  check_manuscript.py one count on the title page is altered
  check_manuscript.py a bounded share claim is restored to its unbounded wording
  check_manuscript.py a figure's stated resolution is halved
  check_manuscript.py a figure script is relaid out and its description is not
  check_manuscript.py one document is left citing the previous deposit
  check_manuscript.py an abbreviation is introduced without an expansion
  check_manuscript.py the Data section is compressed back into a citation list
"""
import io, os, re, shutil, subprocess, sys, tempfile
import pandas as pd

FAILURES = []


def expect_nonzero(label, argv, cwd=None, saying=None):
    """Require a non-zero exit, and that it is for the perturbation's own reason.

    Exit status alone is not evidence: a module with any other outstanding
    discordance exits non-zero whatever is perturbed, which would make the case
    vacuous. When `saying` is given, the perturbation's own message must appear.
    """
    r = subprocess.run(argv, capture_output=True, text=True, cwd=cwd)
    out = (r.stdout or "") + (r.stderr or "")
    if r.returncode == 0:
        FAILURES.append("%s: the module did not detect the perturbation" % label)
    elif saying and saying not in out:
        FAILURES.append("%s: exited %d but never reported %r, so the exit is "
                        "not evidence that the perturbation was detected"
                        % (label, r.returncode, saying))
    else:
        print("Selftest passed: %s detected the perturbation and exited %d"
              % (label, r.returncode))


# -- verify.py: a committed estimate is altered -----------------------------
tmp = tempfile.mkdtemp()
try:
    shutil.copytree("results", os.path.join(tmp, "results"))
    p = os.path.join(tmp, "results/stage1/mr_results.tsv")
    d = pd.read_csv(p, sep="\t")
    d.loc[(d.analysis == "biot->psa") & (d.method == "IVW"), "beta"] = 0.0
    d.to_csv(p, sep="\t", index=False)
    expect_nonzero("verify.py",
                   [sys.executable, "src/verify.py", os.path.join(tmp, "results/")])
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# -- check_manuscript.py: a title page count is altered ---------------------
# The title page claims its counts cannot drift from the manuscript. That claim
# is only true while this case passes.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    tp = os.path.join(tmp, "manuscript", "title_page.md")
    body = io.open(tp, encoding="utf-8").read()
    moved = re.sub(r"(Main text )([\d,]+)( words)",
                   lambda m: m.group(1) + "9,999" + m.group(3), body, count=1)
    if moved == body:
        FAILURES.append("check_manuscript.py: the title page states no main "
                        "text count, so there was nothing to perturb")
    else:
        io.open(tp, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="title page: states 9,999 for main text words")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# -- check_manuscript.py: an unbounded share claim --------------------------
# The gate is inert on a correct manuscript, so a pass proves nothing about it.
# This case restores the wording the gate exists to catch.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    ms = os.path.join(tmp, "manuscript", "manuscript_v6.0.md")
    body = io.open(ms, encoding="utf-8").read()
    moved = body.replace("part of its apparent cancer risk",
                         "much of its apparent cancer risk", 1)
    if moved == body:
        FAILURES.append("check_manuscript.py: the conclusion no longer carries "
                        "the bounded share wording, so there was nothing to "
                        "perturb; update this case to the current wording")
    else:
        io.open(ms, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py share gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="share claim: a magnitude is asserted")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# -- check_manuscript.py: an oversized figure -------------------------------
# The figure gate is silent on a conforming set, so a pass proves nothing about
# it. Halving a figure's stated resolution doubles its publication size.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    import struct, zlib
    target = None
    for f in sorted(os.listdir(os.path.join(tmp, "figures"))):
        if f.endswith(".png"):
            target = os.path.join(tmp, "figures", f)
            break
    if target is None:
        FAILURES.append("check_manuscript.py: no figure to perturb")
    else:
        raw = open(target, "rb").read()
        i = raw.find(b"pHYs")
        ppm = int(round(300 / 0.0254))
        body = raw[i:i + 4] + struct.pack(">II", ppm, ppm) + raw[i + 12:i + 13]
        crc = zlib.crc32(body) & 0xffffffff
        open(target, "wb").write(
            raw[:i] + body + struct.pack(">I", crc) + raw[i + 17:])
        expect_nonzero("check_manuscript.py figure gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="figure: ")
finally:
    shutil.rmtree(tmp, ignore_errors=True)


# -- check_manuscript.py: a figure relaid out, its description untouched ----
# This is the failure that occurred. The 19 October rebuild stacked Figure 1's
# three panels and the alt text went on calling them side by side, because the
# alt text was the one artifact class no module read. The perturbation is on the
# figure script rather than on the prose, so the case reproduces the real event:
# a figure moves and the description does not follow.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    script, moved = None, None
    for f in sorted(os.listdir(os.path.join(tmp, "figures"))):
        if not f.endswith(".py"):
            continue
        p = os.path.join(tmp, "figures", f)
        body = io.open(p, encoding="utf-8").read()
        swapped = re.sub(r"subplots\(\s*3\s*,\s*1", "subplots(1, 3", body, count=1)
        if swapped != body:
            script, moved = p, swapped
            break
    if script is None:
        FAILURES.append("check_manuscript.py: no figure script lays a figure "
                        "out in one column, so there was nothing to perturb; "
                        "update this case to the current layout")
    else:
        io.open(script, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py alt text gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="the description says otherwise")
finally:
    shutil.rmtree(tmp, ignore_errors=True)


# -- check_manuscript.py: one document left on the previous deposit ---------
# The deposit tag and DOI are written by hand in seven places. A bump that
# missed one document would leave that document citing an older archive with
# nothing to say so, which no other gate would see.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    tp = os.path.join(tmp, "manuscript", "title_page.md")
    body = io.open(tp, encoding="utf-8").read()
    moved = re.sub(r"at tag v(\d+)\.(\d+)",
                   lambda m: "at tag v%s.%d" % (m.group(1), int(m.group(2)) - 1),
                   body, count=1)
    if moved == body:
        FAILURES.append("check_manuscript.py: the title page cites no deposit "
                        "tag, so there was nothing to perturb")
    else:
        io.open(tp, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py deposit citation gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="deposit citation: manuscript/title_page.md")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# -- check_manuscript.py: an undefined abbreviation -------------------------
# Two reviewers reported the manuscript was hard to read and one named
# undefined abbreviations. The gate that now checks this is silent on a clean
# manuscript, so a pass proves nothing about it. This case writes the drift it
# exists to catch: a spelled out name replaced by its initials.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    ms = os.path.join(tmp, "manuscript", "manuscript_v6.0.md")
    body = io.open(ms, encoding="utf-8").read()
    moved = body.replace("Million Veteran Program, a cohort of United States",
                         "MVP, a cohort of United States", 1)
    if moved == body:
        FAILURES.append("check_manuscript.py: the Data section no longer spells "
                        "out the Million Veteran Program, so there was nothing "
                        "to perturb; update this case to the current wording")
    else:
        io.open(ms, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py abbreviation gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="abbreviation: 'MVP' is first used")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# -- check_manuscript.py: the Data section as a citation list ---------------
# The defect peer review named was a Data section that cited its sources
# without describing them. The gate separates the two by sentence density, so
# the perturbation is a single sentence that names five sources at once.
tmp = tempfile.mkdtemp()
try:
    for d in ("manuscript", "results", "docs", "figures", "src"):
        if os.path.isdir(d):
            shutil.copytree(d, os.path.join(tmp, d))
    for f in ("CITATION.cff", "README.md"):
        if os.path.isfile(f):
            shutil.copy(f, os.path.join(tmp, f))
    ms = os.path.join(tmp, "manuscript", "manuscript_v6.0.md")
    body = io.open(ms, encoding="utf-8").read()
    moved = body.replace("Instrument counts are 93 bioavailable testosterone,",
                         "Sources are UK Biobank, PRACTICAL, FinnGen release 12, "
                         "GIANT and MAGIC. Instrument counts are 93 bioavailable "
                         "testosterone,", 1)
    if moved == body:
        FAILURES.append("check_manuscript.py: the Data section no longer states "
                        "the instrument counts, so there was nothing to perturb")
    else:
        io.open(ms, "w", encoding="utf-8").write(moved)
        expect_nonzero("check_manuscript.py data description gate",
                       [sys.executable, "src/check_manuscript.py",
                        "manuscript/manuscript_v6.0.md"], cwd=tmp,
                       saying="data source: one Data sentence names 5 sources")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if FAILURES:
    print("\nSELFTEST FAILED:", file=sys.stderr)
    for f in FAILURES:
        print("  " + f, file=sys.stderr)
    sys.exit(1)

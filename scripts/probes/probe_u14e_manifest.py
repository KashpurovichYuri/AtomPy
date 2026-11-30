"""The environment manifest of the U14e review wave: the versions,
the input hashes, the trusted ROHF rung's self-consistency, and a
from-scratch ROHF under a DISTINCT provenance label.  Printed only
(no store writes).

Sections, ``--sections`` choosing them (default: all):

``versions``  Python, PySCF, numpy, scipy, h5py, the BLAS, the commit,
              the machine.
``hashes``    sha256 of every trusted input: the rungs, the basis, the
              ECP, the table's store and its render.
``rung``      The trusted ROHF rung LOADED: its model chemistry, its
              energy rebuilt from its own density, and its stationarity
              -- PySCF's ROHF orbital gradient (the open-closed block
              of Fb, the closed-virtual block of Fa+Fb, the
              open-virtual block of Fa), block by block.  No SCF runs
              here.
``polish``    One second-order SCF started FROM the rung's own density
              under the campaign's forced occupations -- a fixed point
              stays put (dE and the spans are the reading).
``fresh``     The production recipe from scratch
              (:func:`atomterm.reference.run_rohf` with the campaign's
              reference spec) into a SCRATCH chkfile beside the rungs
              -- never the trusted path.  Reported against the rung:
              dE, the occupation pattern, the principal cosines of the
              open and occupied spans, and each open shell's
              ORIENTATIONAL fingerprint -- the traceless tensor
              tau_ab = <<{L_a, L_b}/2>> - l(l+1) delta_ab / 3, whose
              sum of squares a rotation of the solution leaves alone.
              A draw that misses the declared basin is the finding,
              printed, not refused.  The scratch is deleted at exit
              whatever happened.

Run from the repo root:
    OMP_NUM_THREADS=32 python scripts/probes/probe_u14e_manifest.py \\
        | tee logs/probe_u14e_manifest.log
"""

import argparse
import hashlib
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import warnings
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

warnings.simplefilter("ignore")

import numpy as np  # noqa: E402
from pyscf import scf  # noqa: E402
from pyscf.scf import rohf  # noqa: E402

from atomterm.angular import l_matrices  # noqa: E402
from atomterm.cases import campaign_spec  # noqa: E402
from atomterm.reference import occupation_postcheck, run_rohf  # noqa: E402
from atomterm.windows import lm_sectors  # noqa: E402

ATOM = "U14e"
ROOT = Path(__file__).resolve().parents[2]
RUNGS = ROOT / "elements" / ATOM / "rungs"
SCRATCH = RUNGS / "review_tmp"      # the fresh runs' scratch (deleted at exit)
HASHED = ("elements/U14e/rungs/rohf.chk", "elements/U14e/rungs/uhf.chk",
          "data/u_dyall_cut_basis.txt", "data/u_stuttgart_rlc_ecp78.txt",
          "scripts/u14e/vv.json", "scripts/u14e/VV.md")
SECTIONS = ("versions", "hashes", "rung", "polish", "fresh")


def _load_rung(name):
    """One rung LOADED: the molecule from the chk, an ROHF object
    carrying the record (the library's own loader, minus its print)."""
    from pyscf.lib import chkfile
    mol = chkfile.load_mol(str(RUNGS / name))
    rec = chkfile.load(str(RUNGS / name), "scf")
    mf = scf.ROHF(mol)
    mf.__dict__.update(rec)
    mf.converged = True
    return mol, mf


# ----------------------------------------------------------- the environment

def versions() -> None:
    print("===== versions =====", flush=True)
    print(f"  python {platform.python_version()} ({platform.machine()})")
    for pkg in ("pyscf", "numpy", "scipy", "h5py"):
        print(f"  {pkg} {version(pkg)}")
    blas = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
    print(f"  BLAS {blas['name']} {blas.get('version')} "
          f"({blas.get('openblas configuration', 'n/a')})")
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                              capture_output=True, text=True, check=True)
        dirty = subprocess.run(["git", "status", "--porcelain", "-uno"],
                               cwd=ROOT, capture_output=True, text=True,
                               check=True).stdout.strip()
        print(f"  commit {head.stdout.strip()}"
              + (" (tracked tree DIRTY)" if dirty else " (tracked tree clean)"))
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"  commit: not read ({exc})")
    pages = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    print(f"  machine: {os.cpu_count()} cpus, {pages / 2**30:.0f} GiB; "
          f"OMP {os.environ.get('OMP_NUM_THREADS', 'unset')} "
          f"OPENBLAS {os.environ.get('OPENBLAS_NUM_THREADS', 'unset')} "
          f"MKL {os.environ.get('MKL_NUM_THREADS', 'unset')} threads",
          flush=True)


def hashes() -> None:
    print("===== sha256 of the trusted inputs =====", flush=True)
    for rel in HASHED:
        path = ROOT / rel
        if not path.exists():
            print(f"  {rel}: ABSENT")
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"  {digest}  {rel} ({path.stat().st_size} bytes)", flush=True)


# ------------------------------------------------------------------ the SCF

def _chemistry(mol) -> str:
    rows = {}
    for (l, _member), idx in lm_sectors(mol).items():
        rows.setdefault(l, []).extend(idx)
    text = str(mol.ecp)                      # the ECP as the molecule carries it
    nelec = re.search(r"^\s*\S+\s+nelec\s+(\d+)", text, re.M)
    channels = sorted(set(re.findall(r"^\s*\S+\s+([SPDFGH])\s*$", text, re.M)))
    return (f"nao {mol.nao} (AO rows per l: "
            f"{ {l: len(i) for l, i in sorted(rows.items())} }); "
            f"{mol.nelectron} electrons, spin {mol.spin} (2S); "
            f"ECP: {nelec.group(1) if nelec else '?'} core electrons, "
            f"channels {channels}, spin-orbit block present: "
            f"{'spin-orbit' in text.lower() or 'SO' in text}")


def _counts(occ) -> str:
    occ = np.asarray(occ)
    return (f"{int((occ == 2).sum())} closed pairs, {int((occ == 1).sum())} "
            f"open, {int((occ == 0).sum())} virtual")


def _gradient(mol, mf) -> dict:
    """The ROHF orbital gradient of the rung's own orbitals: max|g|
    in PySCF's three blocks (:func:`pyscf.scf.rohf.get_grad`): the
    open-closed block of Fb -- a rotation of the shared closed orbital
    with an open one leaves the alpha density invariant and moves only
    the beta density --, the closed-virtual block of Fa+Fb, the
    open-virtual block of Fa; in Eh; and the spin-summed density."""
    dm = mf.make_rdm1(mf.mo_coeff, mf.mo_occ)
    vhf = mf.get_veff(mol, dm)
    h1 = mf.get_hcore(mol)
    fa, fb = h1 + vhf[0], h1 + vhf[1]
    e = float(mf.energy_tot(dm, h1, vhf))
    g = np.asarray(rohf.get_grad(mf.mo_coeff, mf.mo_occ, (fa, fb)))
    occ = np.asarray(mf.mo_occ)
    closed, open_, vir = occ == 2, occ == 1, occ == 0
    a, b = mf.mo_coeff.T @ fa @ mf.mo_coeff, mf.mo_coeff.T @ fb @ mf.mo_coeff
    return {"e": e,
            "grad": float(np.abs(g).max()),
            "co": float(np.abs(b[np.ix_(open_, closed)]).max()),
            "cv": float(np.abs((a + b)[np.ix_(vir, closed)]).max()),
            "ov": float(np.abs(a[np.ix_(vir, open_)]).max()),
            "dm": np.asarray(dm[0]) + np.asarray(dm[1])}


def _shape(mol, mf, l, lops, rows) -> tuple:
    """The open-shell density's ORIENTATIONAL fingerprint inside one
    l shell: (tau_xx, tau_yy, tau_zz, sum_ab tau_ab^2) of the
    traceless tensor tau_ab = <<{L_a, L_b}/2>> - l(l+1) delta_ab / 3,
    summed over the open orbitals.  A rotation of the solution turns
    tau by R tau R^T: the diagonal moves, the sum of squares does not
    -- two solutions with one sum of squares are one symmetry-broken
    solution, two orientations.  The products L_a L_b are taken in
    the shell's own S-orthonormal basis (L_a |phi> leaves the occupied
    span)."""
    open_ = np.asarray(mf.mo_occ) == 1
    c = np.asarray(mf.mo_coeff)[np.ix_(rows, open_)]
    s = mol.intor("int1e_ovlp")[np.ix_(rows, rows)]
    w, v = np.linalg.eigh(s)
    keep = w > 1e-9 * w.max()
    x = v[:, keep] / np.sqrt(w[keep])          # an S-orthonormal basis of the shell
    co = x.T @ s @ c                            # the open columns in it
    n = float(np.real(np.trace(co.T @ co)))     # the open electrons of this shell
    la = {k: x.T @ lops[k][np.ix_(rows, rows)] @ x @ co for k in "xyz"}
    tau = np.zeros((3, 3))
    for i, a in enumerate("xyz"):
        for j, b in enumerate("xyz"):
            t = 0.5 * (la[a].conj().T @ la[b] + la[b].conj().T @ la[a])
            if a == b:
                t = t - l * (l + 1) / 3 * (co.T @ co)
            tau[i, j] = np.real(np.trace(t))
    return (float(tau[0, 0]), float(tau[1, 1]), float(tau[2, 2]),
            float(np.sum(tau ** 2)), n)


def _cosines(a, b, s) -> np.ndarray:
    """The principal cosines between two S-orthonormal column sets."""
    return np.linalg.svd(np.asarray(a).T @ s @ np.asarray(b),
                         compute_uv=False)


def _against_rung(mol, mf, mol2, mf2) -> None:
    """One ROHF solution against the rung: the open and the occupied
    spans' principal cosines (orientation-dependent), then each open
    shell's orientational fingerprint (not)."""
    c0, c1 = np.asarray(mf.mo_coeff), np.asarray(mf2.mo_coeff)
    occ0, occ1 = np.asarray(mf.mo_occ), np.asarray(mf2.mo_occ)
    s = mf.get_ovlp()
    for name, cls in (("open (occ 1)", lambda o: o == 1),
                      ("occupied", lambda o: o > 0)):
        a, b = cls(occ0), cls(occ1)
        cos = _cosines(c0[:, a], c1[:, b], s)
        print(f"  the {name} spans' principal cosines, rung against "
              f"this run: min {cos.min():.6f}, max {cos.max():.6f}")
    lops = l_matrices(mol)
    by_l = {}
    for (l, _member), idx in lm_sectors(mol).items():
        by_l.setdefault(l, []).extend(idx)
    for l in sorted(by_l):
        rows = sorted(by_l[l])
        a, b = (_shape(mol, mf, l, lops, rows),
                _shape(mol, mf2, l, lops, rows))
        if a[4] < 1e-6 and b[4] < 1e-6:
            continue                            # no open electron in this shell
        print(f"  l = {l} ({a[4]:.3f} open electrons): tau_xx/yy/zz rung "
              f"{a[0]:+.4f}/{a[1]:+.4f}/{a[2]:+.4f}, this run "
              f"{b[0]:+.4f}/{b[1]:+.4f}/{b[2]:+.4f}; the rotation invariant "
              f"sum(tau^2): rung {a[3]:.8f}, this run {b[3]:.8f} "
              f"(d {b[3] - a[3]:+.1e})", flush=True)


def rung() -> None:
    print("===== the trusted ROHF rung, loaded =====", flush=True)
    mol, mf = _load_rung("rohf.chk")
    print(f"  {_chemistry(mol)}")
    print(f"  E = {mf.e_tot:.8f} Eh; converged flag {mf.converged}; "
          f"conv_tol {mf.conv_tol:g}; occupations: {_counts(mf.mo_occ)}")
    r = _gradient(mol, mf)
    print(f"  the energy of its own density: {r['e']:.8f} "
          f"(dE {r['e'] - mf.e_tot:+.2e} Eh)")
    print(f"  ROHF orbital gradient, max |g|: total {r['grad']:.2e}; "
          f"open-closed (Fb) {r['co']:.2e}, closed-virtual (Fa+Fb) {r['cv']:.2e}, "
          f"open-virtual (Fa) {r['ov']:.2e} Eh", flush=True)


def polish() -> None:
    print("===== a second-order SCF from the rung's own density (the "
          "campaign's forced occupations) =====", flush=True)
    spec = campaign_spec(ATOM)
    cfg = spec.atom_config()
    mol, mf = _load_rung("rohf.chk")
    dm = _gradient(mol, mf)["dm"]
    e0 = float(mf.e_tot)
    # the campaign's spec minus its basin gate: the polish starts at
    # the fixed point, so there is no basin to search for
    ref = replace(spec.ref, occ_e_ref=None)
    chk = str(SCRATCH / "rohf_polish.chk")
    SCRATCH.mkdir(parents=True, exist_ok=True)
    Path(chk).unlink(missing_ok=True)
    t0 = time.time()
    mol2, mf2 = run_rohf(cfg, chk, ref=ref, dm0=dm)
    r = _gradient(mol2, mf2)
    print(f"  E = {mf2.e_tot:.8f} (dE {mf2.e_tot - e0:+.2e} Eh against the "
          f"rung); converged {mf2.converged}; gradient {r['grad']:.2e}; "
          f"occupations: {_counts(mf2.mo_occ)}; {time.time() - t0:.0f} s",
          flush=True)
    _against_rung(mol, mf, mol2, mf2)
    Path(chk).unlink(missing_ok=True)


def fresh() -> None:
    print("===== the production recipe from scratch (a DISTINCT "
          "provenance: scratch, deleted at exit) =====", flush=True)
    spec = campaign_spec(ATOM)
    cfg = spec.atom_config()
    mol, mf = _load_rung("rohf.chk")
    chk = str(SCRATCH / "rohf_fresh.chk")
    SCRATCH.mkdir(parents=True, exist_ok=True)
    Path(chk).unlink(missing_ok=True)
    print(f"  reference spec: {spec.ref}")
    t0 = time.time()
    try:
        mol2, mf2 = run_rohf(cfg, chk, ref=spec.ref)
    except RuntimeError as exc:
        print(f"  NOT REPRODUCED from scratch: {exc} ({time.time() - t0:.0f} s)",
              flush=True)
        return
    r = _gradient(mol2, mf2)
    print(f"  E = {mf2.e_tot:.8f} (dE {mf2.e_tot - mf.e_tot:+.2e} Eh against "
          f"the rung; the basin gate's band 1e-04); converged "
          f"{mf2.converged}; gradient {r['grad']:.2e}; occupations: "
          f"{_counts(mf2.mo_occ)}; the open-shell character post-check: "
          f"{occupation_postcheck(mol2, mf2, spec.ref.occ_closed, spec.ref.occ_open)}; "
          f"{time.time() - t0:.0f} s", flush=True)
    _against_rung(mol, mf, mol2, mf2)
    Path(chk).unlink(missing_ok=True)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--sections", nargs="+", default=list(SECTIONS),
                   choices=SECTIONS)
    a = p.parse_args(argv)
    try:
        for name in a.sections:
            {"versions": versions, "hashes": hashes, "rung": rung,
             "polish": polish, "fresh": fresh}[name]()
    finally:
        shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n  scratch removed: {not SCRATCH.exists()}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

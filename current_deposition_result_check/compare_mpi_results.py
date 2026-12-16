#!/usr/bin/env python3
"""
Compare single-process and MPI outputs of the plasma oscillation test
(PlasmaOscillationTest / MPI_CurrentDepositionTest.PlasmaOscillationTest).

Usage:
    python3 compare_mpi_results.py <single_dir> <mpi_dir> [nranks]

Expected files:

    single_dir/
        OscillationTestEx.txt                (iter x Ex)
        OscillationTestElectronDensity.txt   (iter x density)
        FieldEnergy.txt                      (iter energy)

    mpi_dir/
        {r}_OscillationTestEx.txt
        {r}_OscillationTestElectronDensity.txt
        {r}_FieldEnergy.txt

Combining rules:
    * Ex, density  -> concatenate all ranks and sort by (iter, x)
                      (each rank owns a slice of the X-axis)
    * energy       -> SUM per-rank values at each iter
                      (energy is an integral over cells)
"""

import sys
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ----------------------------------------------------------------------------
# I/O helpers
# ----------------------------------------------------------------------------

def read_table(path: Path) -> np.ndarray:
    """Read whitespace-separated numeric table, ignoring blank/comment lines."""
    rows = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([float(tok) for tok in line.split()])
    if not rows:
        return np.empty((0, 0))
    return np.array(rows)


def detect_nranks(mpi_dir: Path) -> int:
    ranks = set()
    for f in mpi_dir.glob("*_OscillationTestEx.txt"):
        try:
            ranks.add(int(f.name.split("_", 1)[0]))
        except ValueError:
            pass
    return len(ranks) if ranks else 0


# ----------------------------------------------------------------------------
# Combining per-rank outputs into "single-process equivalent"
# ----------------------------------------------------------------------------

def combine_field_or_density(single_path: Path, mpi_paths, name: str):
    """
    Combine Ex or density: concatenate all ranks and sort by (iter, x).

    Returns:
        single  (array shape Nx3)
        combined (array shape Nx3, sorted so it matches 'single' ordering)
    """
    single = read_table(single_path)

    ranks = [read_table(p) for p in mpi_paths]
    ranks = [r for r in ranks if r.size]
    if not ranks:
        raise RuntimeError(f"No MPI data for {name}")

    combined = np.vstack(ranks)
    # sort by iter, then x
    combined = combined[np.lexsort((combined[:, 1], combined[:, 0]))]

    return single, combined


def combine_energy(single_path: Path, mpi_paths):
    """
    Combine energy: sum per-rank values at each iter.

    Returns:
        single   (Nx2: iter energy)
        combined (Nx2: iter total-energy)
    """
    single = read_table(single_path)

    ranks = [read_table(p) for p in mpi_paths]
    ranks = [r for r in ranks if r.size]
    if not ranks:
        raise RuntimeError("No MPI energy data")

    # Verify same iter sequence in every rank
    iter0 = ranks[0][:, 0]
    for r in ranks[1:]:
        if not np.array_equal(r[:, 0], iter0):
            raise RuntimeError(
                "Ranks have different iter sequences — cannot sum energy."
            )

    total_energy = np.zeros_like(ranks[0][:, 1])
    for r in ranks:
        total_energy += r[:, 1]

    combined = np.column_stack([iter0, total_energy])
    return single, combined


# ----------------------------------------------------------------------------
# Comparison
# ----------------------------------------------------------------------------

def compare_columns(single, combined, names, atol=1e-10, rtol=1e-10):
    """Compare corresponding columns of two NxC arrays. Returns list of bools."""
    results = []
    if single.shape != combined.shape:
        print(f"    [FAIL] shape mismatch: {single.shape} vs {combined.shape}")
        return [False] * len(names)

    for i, label in enumerate(names):
        a, b = single[:, i], combined[:, i]
        abs_err = np.abs(a - b).max()
        denom = np.abs(a) + 1e-30
        rel_err = (np.abs(a - b) / denom).max()
        ok = np.allclose(a, b, atol=atol, rtol=rtol)
        status = "PASS" if ok else "FAIL"
        print(f"    [{status}] {label:<12} max_abs={abs_err:.3e}  max_rel={rel_err:.3e}")
        results.append(ok)
    return results


def compare_energy(single, combined, atol=1e-10, rtol=1e-10):
    if single.shape != combined.shape:
        print(f"    [FAIL] shape mismatch: {single.shape} vs {combined.shape}")
        return [False, False], None

    a, b = single[:, 1], combined[:, 1]
    abs_err = np.abs(a - b).max()
    denom = np.abs(a) + 1e-30
    rel_err_arr = np.abs(a - b) / denom
    ok = np.allclose(a, b, atol=atol, rtol=rtol)
    status = "PASS" if ok else "FAIL"
    print(f"    [{status}] energy       max_abs={abs_err:.3e}  "
          f"max_rel={rel_err_arr.max():.3e}")

    iter_ok = np.array_equal(single[:, 0], combined[:, 0])
    print(f"    [{'PASS' if iter_ok else 'FAIL'}] iter align   "
          f"({len(single[:, 0])} iters)")
    return [ok, iter_ok], rel_err_arr


# ----------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------

def plot_comparisons(single_ex, combined_ex,
                     single_d, combined_d,
                     single_e, combined_e,
                     energy_rel_diff,
                     out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)

    iters = np.unique(single_ex[:, 0])
    if len(iters) > 6:
        # pick evenly spaced samples
        sel = np.linspace(0, len(iters) - 1, 6).astype(int)
        sample_iters = iters[sel]
    else:
        sample_iters = iters

    # --- Ex snapshots ---
    n = len(sample_iters)
    fig, axes = plt.subplots(2, n, figsize=(4 * n, 7), squeeze=False)
    for col, it in enumerate(sample_iters):
        sm = single_ex[single_ex[:, 0] == it]
        mm = combined_ex[combined_ex[:, 0] == it]

        # Ex
        ax = axes[0, col]
        ax.plot(sm[:, 1], sm[:, 2], "o-", ms=4, label="single")
        ax.plot(mm[:, 1], mm[:, 2], "x--", ms=6, label="MPI")
        ax.set_title(f"Ex @ iter {int(it)}")
        ax.set_xlabel("x"); ax.set_ylabel("Ex")
        ax.grid(True); ax.legend(fontsize=8)

        # Density
        ax = axes[1, col]
        smd = single_d[single_d[:, 0] == it]
        mmd = combined_d[combined_d[:, 0] == it]
        ax.plot(smd[:, 1], smd[:, 2], "o-", ms=4, label="single")
        ax.plot(mmd[:, 1], mmd[:, 2], "x--", ms=6, label="MPI")
        ax.set_title(f"Density @ iter {int(it)}")
        ax.set_xlabel("x"); ax.set_ylabel("density")
        ax.grid(True); ax.legend(fontsize=8)

    fig.suptitle("Field & density snapshots: single vs MPI (reconstructed)")
    plt.tight_layout()
    plt.savefig(out_dir / "fields_density_comparison.png", dpi=110)
    plt.close(fig)

    # --- Ex relative error heat-map-ish ---
    fig, ax = plt.subplots(figsize=(10, 5))
    for it in iters:
        sm = single_ex[single_ex[:, 0] == it]
        mm = combined_ex[combined_ex[:, 0] == it]
        denom = np.abs(sm[:, 2]) + 1e-30
        rel = np.abs(sm[:, 2] - mm[:, 2]) / denom
        ax.plot(sm[:, 1], rel, "o-", ms=3, label=f"iter {int(it)}")
    ax.set_yscale("log")
    ax.set_xlabel("x"); ax.set_ylabel("|Ex_single - Ex_mpi| / |Ex_single|")
    ax.set_title("Per-point Ex relative error")
    ax.grid(True, which="both")
    ax.legend(fontsize=8, ncol=2)
    plt.tight_layout()
    plt.savefig(out_dir / "ex_relative_error.png", dpi=110)
    plt.close(fig)

    # --- Density relative error ---
    fig, ax = plt.subplots(figsize=(10, 5))
    for it in iters:
        sm = single_d[single_d[:, 0] == it]
        mm = combined_d[combined_d[:, 0] == it]
        denom = np.abs(sm[:, 2]) + 1e-30
        rel = np.abs(sm[:, 2] - mm[:, 2]) / denom
        ax.plot(sm[:, 1], rel, "o-", ms=3, label=f"iter {int(it)}")
    ax.set_yscale("log")
    ax.set_xlabel("x"); ax.set_ylabel("|n_single - n_mpi| / |n_single|")
    ax.set_title("Per-point density relative error")
    ax.grid(True, which="both")
    ax.legend(fontsize=8, ncol=2)
    plt.tight_layout()
    plt.savefig(out_dir / "density_relative_error.png", dpi=110)
    plt.close(fig)

    # --- Energy ---
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    axes[0].plot(single_e[:, 0], single_e[:, 1], "o-", label="single")
    axes[0].plot(combined_e[:, 0], combined_e[:, 1], "x--", label="MPI (sum)")
    axes[0].set_xlabel("iter"); axes[0].set_ylabel("field energy")
    axes[0].set_title("Total field energy")
    axes[0].grid(True); axes[0].legend()

    if energy_rel_diff is not None:
        axes[1].plot(single_e[:, 0], energy_rel_diff, "o-")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("iter"); axes[1].set_ylabel("relative difference")
    axes[1].set_title("Energy relative difference")
    axes[1].grid(True, which="both")

    plt.tight_layout()
    plt.savefig(out_dir / "energy_comparison.png", dpi=110)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)

    single_dir = Path(sys.argv[1]).resolve()
    mpi_dir    = Path(sys.argv[2]).resolve()
    nranks     = int(sys.argv[3]) if len(sys.argv) > 3 else detect_nranks(mpi_dir)
    if nranks <= 0:
        print("ERROR: could not detect number of MPI ranks; pass it explicitly.")
        sys.exit(2)

    print(f"Single dir : {single_dir}")
    print(f"MPI    dir : {mpi_dir}")
    print(f"N ranks    : {nranks}")
    print()

    ex_single_path  = single_dir / "OscillationTestEx.txt"
    den_single_path = single_dir / "OscillationTestElectronDensity.txt"
    eng_single_path = single_dir / "FieldEnergy.txt"

    ex_mpi_paths  = [mpi_dir / f"{r}_OscillationTestEx.txt" for r in range(nranks)]
    den_mpi_paths = [mpi_dir / f"{r}_OscillationTestElectronDensity.txt" for r in range(nranks)]
    eng_mpi_paths = [mpi_dir / f"{r}_FieldEnergy.txt" for r in range(nranks)]

    for p in [ex_single_path, den_single_path, eng_single_path, *ex_mpi_paths,
              *den_mpi_paths, *eng_mpi_paths]:
        if not p.exists():
            print(f"ERROR: missing file {p}")
            sys.exit(1)

    # --- Ex ---
    print("=== Ex ===")
    single_ex, combined_ex = combine_field_or_density(
        ex_single_path, ex_mpi_paths, "Ex")
    ok_ex = compare_columns(single_ex, combined_ex,
                            ["iter", "x", "Ex"])

    # --- Density ---
    print("\n=== Density ===")
    single_d, combined_d = combine_field_or_density(
        den_single_path, den_mpi_paths, "density")
    ok_d = compare_columns(single_d, combined_d,
                           ["iter", "x", "density"])

    # --- Energy ---
    print("\n=== Energy ===")
    single_e, combined_e = combine_energy(eng_single_path, eng_mpi_paths)
    ok_e, energy_rel_diff = compare_energy(single_e, combined_e)

    # --- Plots ---
    print("\n=== Writing plots ===")
    plot_out = single_dir.parent / "comparison_plots"
    plot_comparisons(single_ex, combined_ex,
                     single_d, combined_d,
                     single_e, combined_e,
                     energy_rel_diff,
                     plot_out)
    print(f"Plots written to: {plot_out}")

    # --- Summary ---
    all_ok = all(ok_ex) and all(ok_d) and all(ok_e)
    print()
    print("=" * 60)
    print(f"OVERALL: {'PASS' if all_ok else 'FAIL'}")
    print("=" * 60)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
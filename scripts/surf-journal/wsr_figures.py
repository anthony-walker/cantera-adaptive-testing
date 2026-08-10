"""Generate the paper's WSR performance figures from perf_ctdev.yaml (ct-dev,
genuinely catalytic PlatinumSmall/PlatinumSmallLC data), replacing the stale
fork-era figures built from performance.yaml/PlatinumLarge. Mirrors the
visual style of performance.py's total_clocktime_figure/dual_axis_plots, but
reads condition number directly from the YAML's numerical block (best/
lowest-runtime threshold per model) instead of a separate perf.db.

    python wsr_figures.py
"""
import ruamel.yaml
import matplotlib.pyplot as plt

plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16

COLORS = ["#d7191c", "#fdae61", "#abd9e9", "#2c7bb6"]

MODELS = ['Hydrogen', 'GRI', 'A2', 'C5', 'JetA', 'Butane', 'TwoButonane', 'IsoButene',
          'NHeptane', 'IsoOctane', 'Toluene', 'NHexadecanePt', 'MethylFiveDeconatePt',
          'MethylDeconateNHeptanePt', 'TwoMethylnonadecanePt']
SURF = {m: ('PlatinumSmallLC' if m.endswith('Pt') else 'PlatinumSmall') for m in MODELS}
THRESH_TOKENS = ['0ep00'] + [f'1em{i:02d}' for i in range(1, 19)]


def _load_nosurf(yml_name='perf_ctdev_nosurf.yaml', problem='plug_flow_reactor'):
    """Gas-only twin of _load. Case keys are two-part (Model-token) because
    ModelBase only appends the surface name when one is attached."""
    yaml = ruamel.yaml.YAML()
    with open(yml_name) as f:
        d = yaml.load(f)
    rows = []
    for m in MODELS:
        mk = f'{m}-mass'
        if mk not in d or problem not in d[mk]:
            continue
        mass_rt = d[mk][problem]['runtime']
        nspec = d[mk][problem]['thermo']['gas_species']
        best = None
        for tok in THRESH_TOKENS:
            pk = f'{m}-{tok}'
            if pk not in d or problem not in d[pk]:
                continue
            prt = d[pk][problem]['runtime']
            if best is None or prt < best:
                best = prt
        if best is None:
            continue
        rows.append((nspec, mass_rt, best, None))
    rows.sort()
    return rows


def speedup_figure_nosurf(out='figures/speed-up-perf_ctdev_nosurf-plug_flow_reactor.pdf'):
    rows = _load_nosurf()
    species = [r[0] for r in rows]
    speedup = [r[1] / r[2] for r in rows]
    fig, ax = plt.subplots(1, 1)
    ax.loglog(species, speedup, color=COLORS[0], marker="s")
    ax.set_xlim([10, 10000])
    ax.set_ylabel("Speed-up")
    ax.set_xlabel("Number of Species")
    plt.subplots_adjust(bottom=0.15)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")
    print("no-surface min/max speedup:", min(speedup), max(speedup))


def _load(yml_name='perf_ctdev.yaml', problem='plug_flow_reactor'):
    yaml = ruamel.yaml.YAML()
    with open(yml_name) as f:
        d = yaml.load(f)
    rows = []
    for m in MODELS:
        s = SURF[m]
        mk = f'{m}-{s}-mass'
        if mk not in d or problem not in d[mk]:
            continue
        mass_rt = d[mk][problem]['runtime']
        nspec = d[mk][problem]['thermo']['gas_species'] + d[mk][problem]['thermo'].get('surface_species', 0)
        best = None
        for tok in THRESH_TOKENS:
            pk = f'{m}-{s}-{tok}'
            if pk not in d or problem not in d[pk]:
                continue
            prt = d[pk][problem]['runtime']
            if best is None or prt < best[0]:
                num = d[pk][problem]['numerical']
                best = (prt, float(num['condition']))
        if best is None:
            continue
        precon_rt, condition = best
        rows.append((nspec, mass_rt, precon_rt, condition))
    rows.sort()
    return rows


def clocktime_figure(out='figures/clocktime-perf_ctdev-plug_flow_reactor.pdf'):
    rows = _load()
    species = [r[0] for r in rows]
    mass_rt = [r[1] for r in rows]
    precon_rt = [r[2] for r in rows]
    fig, ax = plt.subplots(1, 1)
    ax.loglog(species, mass_rt, color=COLORS[0], marker="s", label="mass")
    ax.loglog(species, precon_rt, color=COLORS[1], marker="s", label="precon.")
    ax.loglog([10, 100000], [0.01, 100], color="k", linestyle=":", label=r"$\mathcal{O}(n)$")
    ax.loglog([10, 10000], [10, 1e7], color="k", linestyle="--", label=r"$\mathcal{O}(n^2)$")
    ax.set_xlim([10, 10000])
    ax.set_ylim([10 ** -2, 10 ** 5])
    ax.set_ylabel("Clocktime [$s$]")
    ax.set_xlabel("Number of Species")
    ax.legend(ncol=2, bbox_to_anchor=(0.5, 1.325), loc='upper center')
    plt.subplots_adjust(bottom=0.15, left=0.15, right=0.9, top=0.75)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")


def speedup_figure(out='figures/speed-up-perf_ctdev-plug_flow_reactor.pdf'):
    rows = _load()
    species = [r[0] for r in rows]
    speedup = [r[1] / r[2] for r in rows]
    fig, ax = plt.subplots(1, 1)
    ax.loglog(species, speedup, color=COLORS[0], marker="s")
    ax.set_xlim([10, 10000])
    ax.set_ylabel("Speed-up")
    ax.set_xlabel("Number of Species")
    plt.subplots_adjust(bottom=0.15)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")
    print("min/max speedup:", min(speedup), max(speedup))


def dax_speed_condition_figure(out='figures/dax-speed-condition-perf_ctdev-plug_flow_reactor.pdf'):
    rows = _load()
    species = [r[0] for r in rows]
    speedup = [r[1] / r[2] for r in rows]
    condition = [r[3] for r in rows]
    fig, ax1 = plt.subplots(1, 1)
    ax1.loglog(species, speedup, color=COLORS[0], marker="s")
    ax1.set_xlim([10, 10000])
    ax1.set_ylabel("Speed-up", color=COLORS[0])
    ax1.set_xlabel("Number of Species")
    ax2 = ax1.twinx()
    ax2.loglog(species, condition, color=COLORS[1], marker="s")
    ax2.set_ylabel("Condition Number", color=COLORS[1])
    plt.subplots_adjust(left=0.15, bottom=0.15, right=0.85)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")


def speedup_figure_combined(out='figures/speed-up-perf_ctdev_combined-plug_flow_reactor.pdf'):
    """Gas-only and with-surface speed-ups on one axes (replaces the paper's
    former two-panel fig:wsr_noplat/fig:wsr_plat_so for direct comparison)."""
    rows_n = _load_nosurf()
    rows_s = _load()
    fig, ax = plt.subplots(1, 1)
    ax.loglog([r[0] for r in rows_n], [r[1] / r[2] for r in rows_n],
              color=COLORS[3], marker="o", label="gas only")
    ax.loglog([r[0] for r in rows_s], [r[1] / r[2] for r in rows_s],
              color=COLORS[0], marker="s", label="with surface")
    ax.set_xlim([10, 10000])
    ax.set_ylabel("Speed-up")
    ax.set_xlabel("Number of Species")
    ax.legend(loc="upper left")
    plt.subplots_adjust(bottom=0.15)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")


if __name__ == "__main__":
    clocktime_figure()
    speedup_figure()
    speedup_figure_nosurf()
    speedup_figure_combined()
    dax_speed_condition_figure()

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

run_dir = Path("~/crickets/socialmodel/social_stress_V1/src/ibm/runs_15_12_2026_115842_vigilanceOFF/").expanduser()

panels = [
    {"letter": "A", "risk": 0.05, "autocorr": 0.0, "title": "No autocorrelation"},
    {"letter": "B", "risk": 0.05, "autocorr": 0.3, "title": "Autocorrelation"},
    {"letter": "C", "risk": 0.10, "autocorr": 0.0, "title": "No autocorrelation"},
    {"letter": "D", "risk": 0.05, "autocorr": 0.9, "title": "Autocorrelation"},
]

expected_individuals = 20
plot_times = np.arange(-25, 101)
run_data = [[] for _ in panels]
seen_seeds = set()


def read_parameters(summary_file):
    parameters = {}
    with summary_file.open() as f:
        for line in f:
            fields = line.strip().split(";")
            if len(fields) >= 2 and fields[0] in {
                "risk", "autocorr", "tmax_stress_influx", "seed", "group_size"
            }:
                try:
                    parameters[fields[0]] = (
                        int(fields[1]) if fields[0] == "seed" else float(fields[1])
                    )
                except ValueError:
                    pass
    return parameters


# Load each run separately, keeping the individual trajectories and run identity.
for summary_file in sorted(run_dir.glob("sim_stress_*")):
    if not summary_file.is_file() or summary_file.name.endswith("iters.csv"):
        continue

    iteration_file = Path(str(summary_file) + "iters.csv")
    if not iteration_file.exists() or iteration_file.stat().st_size == 0:
        continue

    parameters = read_parameters(summary_file)
    if not {"risk", "autocorr", "seed"}.issubset(parameters):
        print(f"Skipping: missing risk/autocorr/seed in {summary_file.name}")
        continue
    if parameters.get("tmax_stress_influx") != 5:
        continue

    panel_index = next(
        (i for i, panel in enumerate(panels)
         if abs(parameters["risk"] - panel["risk"]) < 0.001
         and abs(parameters["autocorr"] - panel["autocorr"]) < 0.001),
        None,
    )
    if panel_index is None:
        continue

    seed = parameters["seed"]
    if seed in seen_seeds:
        raise ValueError(
            f"Duplicate seed {seed}: {summary_file.name}. "
            "Check whether these runs are independent before pooling them."
        )

    data = pd.read_csv(iteration_file, sep=";")
    if not {"time", "individual", "hormone"}.issubset(data.columns):
        print(f"Skipping: unexpected columns in {iteration_file.name}")
        continue

    # Keep the same time alignment and plotting window as the original script.
    data["plot_time"] = pd.to_numeric(data["time"], errors="coerce") - 100
    data["hormone"] = pd.to_numeric(data["hormone"], errors="coerce")
    data = data[data["plot_time"].between(-25, 100)]

    # One row per time point, one column per sampled individual.
    if data.duplicated(["plot_time", "individual"]).any():
        print(f"Skipping: duplicate individual/time rows in {iteration_file.name}")
        continue
    traces = data.pivot(index="plot_time", columns="individual", values="hormone")
    if (
        len(traces.index) != len(plot_times)
        or not np.array_equal(traces.index.to_numpy(), plot_times)
        or traces.shape[1] != expected_individuals
        or not np.isfinite(traces.to_numpy()).all()
    ):
        print(f"Skipping: incomplete or non-finite trajectories in {iteration_file.name}")
        continue

    if ((traces < 0) | (traces > 1)).any().any():
        print(f"Warning: hormone values outside [0, 1] in {iteration_file.name}")

    # First aggregation: average across the 20 sampled individuals.
    run_mean = traces.mean(axis=1)
    run_data[panel_index].append({
        "name": summary_file.name,
        "seed": seed,
        # runs from before groups existed have no group_size line: treat as 1
        "group_size": int(parameters.get("group_size", 1)),
        "traces": traces,
        "mean": run_mean,
    })
    seen_seeds.add(seed)

if not any(run_data):
    raise RuntimeError(f"No usable runs found in {run_dir}")

# one colour per group size (the same colour is used in every panel)
group_sizes = sorted({run["group_size"] for runs in run_data for run in runs})
group_colours = {size: plt.get_cmap("tab10")(i % 10)
                 for i, size in enumerate(group_sizes)}

# Second aggregation: equal weight to each independently evolved population,
# calculated separately for each group size.
summary_rows = []
run_mean_rows = []

for panel, runs in zip(panels, run_data):
    # tell the console how many runs this panel contains, and of which group sizes
    breakdown = ", ".join(
        f'n={size}: {sum(run["group_size"] == size for run in runs)}'
        for size in group_sizes
        if any(run["group_size"] == size for run in runs))
    print(f'Panel {panel["letter"]}: {len(runs)} runs ({breakdown})')

    for run in runs:
        for time, hormone in run["mean"].items():
            run_mean_rows.append({
                "panel": panel["letter"],
                "risk": panel["risk"],
                "autocorr": panel["autocorr"],
                "group_size": run["group_size"],
                "run": run["name"],
                "seed": run["seed"],
                "plot_time": time,
                "mean_hormone": hormone,
            })

    for size in group_sizes:
        size_runs = [run for run in runs if run["group_size"] == size]
        if not size_runs:
            continue

        means = pd.concat([run["mean"] for run in size_runs], axis=1)
        grand_mean = means.mean(axis=1)
        between_sd = means.std(axis=1, ddof=1)   # NaN if there is only one run
        for time in means.index:
            summary_rows.append({
                "panel": panel["letter"],
                "risk": panel["risk"],
                "autocorr": panel["autocorr"],
                "group_size": size,
                "plot_time": time,
                "n_runs": len(size_runs),
                "mean_hormone": grand_mean.loc[time],
                "between_run_sd": between_sd.loc[time],
            })

summary = pd.DataFrame(summary_rows)
summary.to_csv(run_dir / "trajectory_summary.csv", index=False)
pd.DataFrame(run_mean_rows).to_csv(
    run_dir / "run_mean_trajectories.csv", index=False
)


def plot_panels(show_individuals):
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharex=True, sharey=True)
    fig.suptitle("V2 Model - V1 with vigilance OFF", fontsize=14)

    for i, (ax, panel, runs) in enumerate(zip(axes.flat, panels, run_data)):
        # thin lines: one per run (run mean) or per sampled individual,
        # coloured by the group size of the run
        for run in runs:
            colour = group_colours[run["group_size"]]
            if show_individuals:
                for individual in run["traces"].columns:
                    ax.plot(plot_times, run["traces"][individual].to_numpy(),
                            color=colour, linewidth=0.6, alpha=0.12)
            else:
                ax.plot(plot_times, run["mean"].to_numpy(),
                        color=colour, linewidth=1, alpha=0.55)

        # thick line (and band) for the grand mean of each group size
        for size in group_sizes:
            stats = summary[(summary["panel"] == panel["letter"])
                            & (summary["group_size"] == size)]
            if stats.empty:
                continue

            colour = group_colours[size]
            time = stats["plot_time"].to_numpy()
            mean = stats["mean_hormone"].to_numpy()
            sd = stats["between_run_sd"].to_numpy()

            if stats["n_runs"].iloc[0] >= 2:
                ax.fill_between(time, mean - sd, mean + sd,
                                color=colour, alpha=0.15, linewidth=0)
            ax.plot(time, mean, color=colour, linewidth=2.2)

        ax.set_xlim(-25, 100)
        ax.set_ylim(0, 1)
        ax.set_xticks([-25, 0, 25, 50, 75, 100])
        ax.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
        ax.set_title(f'{panel["letter"]}: {panel["title"]}')
        ax.text(
            0.98, 0.95,
            f'risk: {panel["risk"]:.2f}\nautocorrelation: {panel["autocorr"]:.1f}'
            f'\nn runs: {len(runs)}',
            transform=ax.transAxes, ha="right", va="top", fontsize=9
        )
        if i in (2, 3):
            ax.set_xlabel("Time, t")
        if i in (0, 2):
            ax.set_ylabel("Hormone level")

    legend = [Line2D([0], [0], color=group_colours[size], linewidth=2.2,
                     label=f"Group size {size}")
              for size in group_sizes]
    legend += [
        Line2D([0], [0], color="grey", linewidth=0.8, alpha=0.55,
               label="Individual traces" if show_individuals else "Run means"),
        Line2D([0], [0], color="grey", linewidth=2.2,
               label="Grand mean (per group size)"),
        Patch(facecolor="grey", alpha=0.25, label="±1 SD across run means"),
    ]
    fig.legend(handles=legend, loc="lower center", ncol=4)
    fig.tight_layout(rect=[0, 0.12, 1, 0.94])

    suffix = "individuals" if show_individuals else "run_means"
    for extension in ("png", "pdf"):
        filename = run_dir / f"run_{suffix}.{extension}"
        fig.savefig(filename, dpi=300)
        print("Saved:", filename)
    plt.close(fig)


plot_panels(show_individuals=True)
plot_panels(show_individuals=False)

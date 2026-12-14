import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Run from examples/ after scaling_test.sh. Plots go to scaling_runs/.


# read a table written by scaling_test.sh (one block per run) and average
# the time column over the runs for each thread count
def read_table(fname, tcol):
    data = []
    for line in open(fname):
        cols = line.split()
        if cols and cols[0].isdigit():
            data.append([float(c) for c in cols])
    data = np.array(data)
    threads = np.unique(data[:, 0])
    rows = [data[data[:, 0] == nt] for nt in threads]
    time = np.array([r[:, tcol].mean() for r in rows])
    tmin = np.array([r[:, tcol].min() for r in rows])
    tmax = np.array([r[:, tcol].max() for r in rows])
    return threads, time, tmin, tmax, data


def thread_axis(ax):
    ticks = [1, 2, 4, 8, 12, 16, 24, 36]   # 18 and 32 left out: labels overlap
    ax.set_xscale("log", base=2)
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("number of OpenMP threads")
    ax.grid(True, which="major", color="0.9")


# one-hue colormap (light -> dark blue), light end trimmed so it shows on white
cmap = LinearSegmentedColormap.from_list("blues", plt.cm.Blues(np.linspace(0.35, 1, 256)))

# strong: threads time speedup eff     weak: threads N time eff
s_threads, s_time, s_min, s_max, _ = read_table("strong_speedup.txt", 1)
w_threads, w_time, _, _, w_data = read_table("weak_speedup.txt", 2)
w_N = np.array([w_data[w_data[:, 0] == nt, 1][0] for nt in w_threads])
s_speedup = s_time[0] / s_time
s_eff = 100 * s_time[0] / (s_threads * s_time)
w_eff = 100 * w_time[0] / w_time

## 1. strong scaling: time vs threads, colored by speedup
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.plot(s_threads, s_time[0] / s_threads, "--", color="gray", lw=1, label="ideal ($T_1/p$)")
ax.plot(s_threads, s_time, "-", color="lightgray", lw=1.5, zorder=1)
ax.errorbar(s_threads, s_time, yerr=[s_time - s_min, s_max - s_time], fmt="none",
            ecolor="gray", capsize=3, zorder=2)
sc = ax.scatter(s_threads, s_time, c=s_speedup, cmap=cmap, s=60,
                edgecolors="white", linewidths=1, zorder=3)
fig.colorbar(sc, ax=ax, label="speedup $T_1/T_p$")
thread_axis(ax)
ax.set_yscale("log")
ax.set_ylabel("wall time (s)")
ax.set_title("Strong scaling, N = 40000, 5000 steps (mean of 3 runs)")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("scaling_runs_v2/strong_scaling.png", dpi=200)

## 2. weak scaling: time vs threads, colored by N (ideal is flat at T_1)
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.axhline(w_time[0], ls="--", color="gray", lw=1, label="ideal ($T_1$)")
ax.plot(w_threads, w_time, "-", color="lightgray", lw=1.5, zorder=1)
sc = ax.scatter(w_threads, w_time, c=w_N, cmap=cmap, s=60,
                edgecolors="white", linewidths=1, zorder=3)
fig.colorbar(sc, ax=ax, label="number of particles N")
thread_axis(ax)
ax.set_ylim(0, None)
ax.set_ylabel("wall time (s)")
ax.set_title("Weak scaling, 2500 particles/thread, 5000 steps (mean of 3 runs)",
             fontsize=11)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig("scaling_runs_v2/weak_scaling.png", dpi=200)

## 3. parallel efficiency: strong and weak together
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.axhline(100, ls="--", color="gray", lw=1, label="ideal")
# the two curves nearly coincide: strong as large open circles, weak as small
# filled squares on top, so both stay visible
ax.plot(s_threads, s_eff, "-o", color="#1f5fa8", lw=2, ms=11, mfc="white", mew=2,
        label="strong (N = 40000)")
ax.plot(w_threads, w_eff, "-s", color="#d9822b", lw=1.5, ms=5,
        label="weak (2500 particles/thread)")
thread_axis(ax)
ax.set_ylim(0, 110)
ax.set_ylabel("parallel efficiency (%)")
ax.set_title("Parallel efficiency (mean of 3 runs)")
ax.legend(frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig("scaling_runs_v2/efficiency.png", dpi=200)

## 4. strong scaling, weak scaling and efficiency side by side, as a 3-panel pdf
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(17, 4.5))

ax1.plot(s_threads, s_time[0] / s_threads, "--", color="gray", lw=1, label="ideal ($T_1/p$)")
ax1.plot(s_threads, s_time, "-", color="lightgray", lw=1.5, zorder=1)
ax1.errorbar(s_threads, s_time, yerr=[s_time - s_min, s_max - s_time], fmt="none",
             ecolor="gray", capsize=3, zorder=2)
sc = ax1.scatter(s_threads, s_time, c=s_speedup, cmap=cmap, s=60,
                 edgecolors="white", linewidths=1, zorder=3)
fig.colorbar(sc, ax=ax1, label="speedup $T_1/T_p$")
thread_axis(ax1)
ax1.set_yscale("log")
ax1.set_ylabel("wall time (s)")
ax1.set_title("(a) Strong scaling, N = 40000", fontsize=11)
ax1.legend(frameon=False)

ax2.axhline(w_time[0], ls="--", color="gray", lw=1, label="ideal ($T_1$)")
ax2.plot(w_threads, w_time, "-", color="lightgray", lw=1.5, zorder=1)
sc = ax2.scatter(w_threads, w_time, c=w_N, cmap=cmap, s=60,
                 edgecolors="white", linewidths=1, zorder=3)
fig.colorbar(sc, ax=ax2, label="number of particles N")
thread_axis(ax2)
ax2.set_ylim(0, None)
ax2.set_ylabel("wall time (s)")
ax2.set_title("(b) Weak scaling, 2500 particles/thread", fontsize=11)
ax2.legend(frameon=False, loc="upper left")

ax3.axhline(100, ls="--", color="gray", lw=1, label="ideal")
ax3.plot(s_threads, s_eff, "-o", color="#1f5fa8", lw=2, ms=11, mfc="white", mew=2,
         label="strong (N = 40000)")
ax3.plot(w_threads, w_eff, "-s", color="#d9822b", lw=1.5, ms=5,
         label="weak (2500 particles/thread)")
thread_axis(ax3)
ax3.set_ylim(0, 110)
ax3.set_ylabel("parallel efficiency (%)")
ax3.set_title("(c) Parallel efficiency", fontsize=11)
ax3.legend(frameon=False, loc="lower left")

fig.suptitle("5000 steps, mean of 3 runs", fontsize=11)
fig.tight_layout()
fig.savefig("scaling_runs_v2/scaling.pdf")

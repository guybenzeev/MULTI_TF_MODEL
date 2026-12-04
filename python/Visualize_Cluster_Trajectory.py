"""Plot immutable production washout results without running a simulation."""

from collections import defaultdict
from itertools import islice

import matplotlib.pyplot as plt
import numpy as np

import multitf


def physical_cluster_statistics(results, iteration_id=None):
    """Average over iterations observed at each exact physical sampling time.

    Mean size averages the per-iteration means (empty iterations count as zero).
    Maximum size is the largest recorded cluster over the contributing iterations.
    """
    totals = {}
    for _, sample in results.get_physical_cluster_samples(iteration_id):
        distribution = sample.size_distribution
        if sum(size * count for size, count in distribution.items()) != sample.bound_proteins:
            raise ValueError("Physical cluster sizes disagree with the recorded bound protein count.")
        row = totals.setdefault(sample.time, [0, 0, 0., 0, defaultdict(int)])
        row[0] += 1
        row[1] += sample.clusters
        row[2] += sample.mean_size
        row[3] = max(row[3], sample.max_size)
        for size, count in distribution.items():
            row[4][size] += count
    times = sorted(totals)
    sizes = sorted({size for row in totals.values() for size in row[4]})
    rows = [totals[t] for t in times]
    return {
        "times": np.asarray(times),
        "observation_counts": np.asarray([row[0] for row in rows], dtype=int),
        "mean_cluster_count": np.asarray([row[1] / row[0] for row in rows]),
        "mean_cluster_size": np.asarray([row[2] / row[0] for row in rows]),
        "maximum_cluster_size": np.asarray([row[3] for row in rows], dtype=int),
        "abundance_by_size": {size: np.asarray([row[4].get(size, 0) / row[0] for row in rows]) for size in sizes},
    }


class Visualize_Cluster_Trajectory:
    """Plot native cluster statistics. All plot methods return (figure, axes).

    Common keyword options are time_range, x_lim, y_lim, figsize, title,
    legend, save_path, and ax. Pass previously computed data to the curve and
    physical plot methods to reuse the same statistics in multiple figures.
    """

    def __init__(self, results):
        self.results = results

    @staticmethod
    def _axes(ax=None, figsize=None):
        return plt.subplots(figsize=figsize) if ax is None else (ax.figure, ax)

    @staticmethod
    def _finish(fig, ax, *, x_label, y_label, x_lim=None, y_lim=None,
                time_range=None, title=None, legend=True, save_path=None):
        ax.set(xlabel=x_label, ylabel=y_label)
        if title is not None:
            ax.set_title(title)
        if x_lim is not None or time_range is not None:
            ax.set_xlim(x_lim if x_lim is not None else time_range)
        if y_lim is not None:
            ax.set_ylim(y_lim)
        if legend and ax.get_legend_handles_labels()[0]:
            ax.legend()
        if save_path is not None:
            fig.savefig(save_path, bbox_inches="tight")
        return fig, ax

    @staticmethod
    def _filter(initial_size, iteration_id, specific_count=None):
        return multitf.ClusterFilter(initial_size=initial_size, iteration_id=iteration_id,
                                     specific_count=specific_count)

    def plot_trajectories(self, initial_size=None, iteration_id=None, cluster_id=None,
                          max_trajectories=10, normalize=False, ax=None, figsize=None, **options):
        if max_trajectories < 0:
            raise ValueError("max_trajectories must be nonnegative.")
        if cluster_id is not None:
            if iteration_id is None:
                raise ValueError("Select an iteration when specifying a cluster ID.")
            view = self.results.get_cluster(iteration_id, cluster_id)
            clusters = [view] if initial_size is None or view.initial_size == initial_size else []
        else:
            clusters = self.results.get_trajectories(self._filter(initial_size, iteration_id))
        fig, ax = self._axes(ax, figsize)
        for cluster in islice(clusters, max_trajectories):
            times, counts = cluster.get_trajectory()
            if cluster.observation_duration > times[-1]:
                times = np.append(times, cluster.observation_duration)
                counts = np.append(counts, counts[-1])
            values = counts / cluster.initial_size if normalize else counts
            ax.step(times, values, where="post", label=f"Iteration {cluster.iteration_id}, cluster {cluster.cluster_id}")
            if cluster.censored:
                ax.plot(times[-1], values[-1], "+", color=ax.lines[-1].get_color())
        return self._finish(fig, ax, x_label="Time since washout",
                            y_label="Surviving protein fraction" if normalize else "Surviving original proteins", **options)

    def _curves(self, data, y_label, axis, figsize, options):
        fig, ax = self._axes(axis, figsize)
        for size, row in sorted(data["groups"].items()):
            ax.step(data["times"], row["values"], where="post", label=f"Initial size {size}")
        return self._finish(fig, ax, x_label="Time since washout", y_label=y_label, **options)

    def plot_mean_washout(self, times=None, normalize=True, initial_size=None, iteration_id=None,
                          scope=multitf.ClusterScope.ALL, data=None, ax=None, figsize=None, **options):
        if data is None:
            data = self.results.get_mean_washout_curves(
                times, normalize, self._filter(initial_size, iteration_id), scope)
        label = "Mean surviving protein fraction" if normalize else "Mean surviving original proteins"
        return self._curves(data, label, ax, figsize, options)

    def plot_extinction_survival(self, times=None, initial_size=None, iteration_id=None,
                                 scope=multitf.ClusterScope.ALL, data=None, ax=None, figsize=None, **options):
        if data is None:
            data = self.results.get_survival_curves(times, self._filter(initial_size, iteration_id), scope)
        return self._curves(data, "Probability at least one original protein remains", ax, figsize, options)

    def plot_washout_histogram(self, initial_size=None, iteration_id=None, bins="auto", normalize=False,
                               scope=multitf.ClusterScope.ALL, ax=None, figsize=None, **options):
        rows = self.results.get_extinction_observations(self._filter(initial_size, iteration_id), scope)
        fig, ax = self._axes(ax, figsize)
        for size in np.unique(rows["initial_size"]):
            group = rows["initial_size"] == size
            complete = group & rows["completed"].astype(bool)
            censored = np.count_nonzero(group & ~complete)
            if np.any(complete):
                ax.hist(rows["time"][complete], bins=bins, density=normalize, histtype="step",
                        label=f"Size {size} ({complete.sum()} observed, {censored} censored)")
            elif censored:
                ax.plot([], [], label=f"Size {size} ({censored} censored, no observed extinctions)")
        return self._finish(fig, ax, x_label="Observed cluster extinction time",
                            y_label="Completed washout density" if normalize else "Completed washouts", **options)

    def plot_mean_extinction_by_size(self, initial_size=None, iteration_id=None, horizon=None, mu=None,
                                     bootstrap=0, seed=0, scope=multitf.ClusterScope.ALL,
                                     ax=None, figsize=None, **options):
        """Optional percentile intervals resample whole contributing iterations.

        Bootstrap intervals are available for fully observed groups with at
        least two contributing iterations. A horizon selects the Kaplan–Meier
        restricted mean. Without a horizon, unidentified means are omitted.
        """
        if bootstrap < 0 or (mu is not None and mu <= 0):
            raise ValueError("Use a nonnegative bootstrap count and positive dissociation rate.")
        selection = self._filter(initial_size, iteration_id)
        stats = self.results.get_statistics(selection, scope, horizon)
        rows = self.results.get_extinction_observations(selection, scope) if bootstrap else None
        if bootstrap and horizon is not None:
            raise ValueError("Bootstrap intervals are available for unrestricted fully observed means.")
        fig, ax = self._axes(ax, figsize)
        rng = np.random.default_rng(seed)
        plotted = []
        for size, row in sorted(stats.items()):
            mean = row.restricted_mean if horizon is not None else row.mean
            if mean is None:
                continue
            plotted.append(size)
            ax.plot(size, mean, "o", color="C0")
            ax.annotate(f"n={row.clusters}", (size, mean), xytext=(4, 4), textcoords="offset points")
            if bootstrap and not row.censored:
                mask = rows["initial_size"] == size
                _, groups = np.unique(rows["iteration_id"][mask], return_inverse=True)
                counts = np.bincount(groups)
                sums = np.bincount(groups, weights=rows["time"][mask])
                if len(counts) > 1:
                    estimates = np.empty(bootstrap)
                    for i in range(bootstrap):
                        sampled = rng.integers(len(counts), size=len(counts))
                        estimates[i] = sums[sampled].sum() / counts[sampled].sum()
                    low, high = np.quantile(estimates, [0.025, 0.975])
                    ax.vlines(size, low, high, color="C0")
        if plotted and mu is not None:
            if horizon is None:
                expected = [sum(1 / (mu * j) for j in range(1, k + 1)) for k in plotted]
            else:
                t = np.linspace(0, horizon, 1001)
                curves = [1 - (1 - np.exp(-mu * t))**k for k in plotted]
                expected = [np.sum((y[1:] + y[:-1]) * np.diff(t) / 2) for y in curves]
            ax.plot(plotted, expected, "--", label="Independent dissociation")
        label = "Mean extinction time" if horizon is None else f"Restricted mean extinction time through {horizon:g}"
        return self._finish(fig, ax, x_label="Initial cluster size", y_label=label, **options)

    def plot_initial_size_distribution(self, initial_size=None, iteration_id=None, normalize=False,
                                       ax=None, figsize=None, **options):
        distribution = self.results.get_initial_size_distribution(iteration_id)
        sizes = sorted(size for size in distribution if initial_size is None or size == initial_size)
        values = np.asarray([distribution[size] for size in sizes], dtype=float)
        if normalize and values.size:
            values /= sum(distribution.values())
        fig, ax = self._axes(ax, figsize)
        ax.bar(sizes, values)
        return self._finish(fig, ax, x_label="Initial physical cluster size",
                            y_label="Fraction of initial clusters" if normalize else "Initial clusters", **options)

    def plot_specific_composition(self, times, specific_counts, initial_size=None, iteration_id=None, normalize=True,
                                   scope=multitf.ClusterScope.ALL, ax=None, figsize=None, **options):
        fig, ax = self._axes(ax, figsize)
        for count in specific_counts:
            data = self.results.get_mean_washout_curves(
                times, normalize, self._filter(initial_size, iteration_id, count), scope)
            for size, row in sorted(data["groups"].items()):
                ax.step(data["times"], row["values"], where="post", label=f"Size {size}, {count} specifically bound")
        label = "Mean surviving protein fraction" if normalize else "Mean surviving original proteins"
        return self._finish(fig, ax, x_label="Time since washout", y_label=label, **options)

    def plot_physical_clusters(self, metric="abundance", iteration_id=None, initial_size=None,
                               data=None, ax=None, figsize=None, **options):
        if metric not in {"heatmap", "abundance", "mean_cluster_size", "maximum_cluster_size", "mean_cluster_count"}:
            raise ValueError("Unknown physical cluster metric.")
        if data is None:
            data = physical_cluster_statistics(self.results, iteration_id)
        fig, ax = self._axes(ax, figsize)
        times = data["times"]
        if metric in {"heatmap", "abundance"}:
            groups = {size: y for size, y in data["abundance_by_size"].items()
                      if initial_size is None or size == initial_size}
            label = "Physical cluster size" if metric == "heatmap" else "Mean physical cluster count"
            if metric == "heatmap" and groups:
                sizes = np.arange(min(groups), max(groups) + 1)
                values = np.asarray([groups.get(k, np.zeros(len(times))) for k in sizes])
                mesh = ax.pcolormesh(times, sizes, values, shading="nearest")
                fig.colorbar(mesh, ax=ax, label="Mean physical cluster count")
            elif metric == "abundance":
                for size, y in groups.items():
                    ax.plot(times, y, marker=".", label=f"Physical size {size}")
        else:
            label = metric.replace("cluster", "physical cluster").replace("_", " ").capitalize()
            ax.plot(times, data[metric], marker=".")
        return self._finish(fig, ax, x_label="Time since washout", y_label=label, **options)

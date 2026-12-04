from __future__ import annotations

import csv
import math
import operator
import os
from collections.abc import Mapping, Sequence
from itertools import islice
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np


class Visualize_Multi_Trajectory:
    """Visualize trajectories that use the C++ multi-protein state IDs."""

    def __init__(self, trajectory):
        self.trajectory = trajectory
        self._native = trajectory if hasattr(trajectory, "get_state_matrix") else None
        self._occupancy_path = None
        self._chain_length = None
        self.on_binding_time = None

    @classmethod
    def from_occupancy_csv(cls, csv_path, *, chain_length=None):
        """Load occupancy data. Supply chain_length for legacy CSVs."""
        visualizer = cls(None)
        visualizer._chain_length = chain_length
        visualizer._occupancy_path = Path(csv_path).resolve()
        with visualizer._occupancy_path.open(newline="", encoding="utf-8-sig") as csv_file:
            header = next(csv.reader(csv_file), [])
            if not {"time", "occupancy"}.issubset(header):
                raise ValueError("Expected CSV columns named time and occupancy")
            metadata = dict(field.split("=", 1) for field in header if "=" in field)
            if "length" in metadata:
                visualizer._chain_length = int(metadata["length"])
            if "onBindingTime" in metadata:
                visualizer.on_binding_time = float(metadata["onBindingTime"])
        return visualizer

    def _occupancy_rows(self, *, markers_only=False):
        """Yield the sample index, time, count, and phase in file order."""
        with self._occupancy_path.open(newline="", encoding="utf-8-sig") as csv_file:
            reader = csv.reader(csv_file)
            header = next(reader)
            time_column = header.index("time")
            count_column = header.index("occupancy")
            phase_column = header.index("phase") if "phase" in header else None
            if markers_only and phase_column is None:
                raise ValueError("An off-binding occupancy CSV with cycle markers is required")
            index = 0
            previous_time = 0.0
            for row in reader:
                if not row:
                    continue
                phase = row[phase_column] if phase_column is not None and phase_column < len(row) else ""
                sample_index = index
                index += 1
                if markers_only and phase not in {"binding_off", "empty"}:
                    continue
                try:
                    time = float(row[time_column])
                    count = int(row[count_column])
                except (IndexError, ValueError) as error:
                    raise ValueError(f"Invalid occupancy CSV row {reader.line_num}") from error
                if not math.isfinite(time) or time < previous_time or count < 0:
                    raise ValueError(f"Invalid time or occupancy on CSV row {reader.line_num}")
                previous_time = time
                yield sample_index, time, count, phase
            if index == 0:
                raise ValueError("Occupancy CSV must contain at least one sample")

    def plot_occupancy(self, initial_occupancy=0, *, iteration=None, show=True):
        """Plot bound molecules per chain site and return the figure and axes.

        For event trajectories, pass the starting count if it was nonzero.
        Occupancy CSVs supply their own starting count.
        Select a zero-based off-binding iteration with `iteration`.
        The plot keeps the original trajectory timestamps.
        """
        if self._native is not None:
            times, fractions = self._native.get_occupancy_fraction(iteration)
            if iteration is None and times[-1] < self._native.get_recorded_runtime():
                times = np.append(times, self._native.get_recorded_runtime())
                fractions = np.append(fractions, fractions[-1])
        else:
            times, fractions = self._legacy_occupancy_fraction(initial_occupancy, iteration)

        fig, ax = plt.subplots()
        ax.step(times, fractions, where="post", marker="o" if len(times) == 1 else None)
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Bound fraction")
        title = "Protein occupancy"
        if iteration is not None:
            title += f" (iteration {iteration})"
        ax.set_title(title)
        ax.set_ylim(bottom=0)
        fig.tight_layout()
        if show:
            plt.show()
        return fig, ax

    def _legacy_occupancy_fraction(self, initial_occupancy, iteration):
        if self._occupancy_path is not None:
            chain_length = self._chain_length
            rows = self._occupancy_rows()
            if iteration is not None:
                iteration = operator.index(iteration)
                if iteration < 0:
                    raise IndexError("Off-binding iteration must be nonnegative")
                cycle = next(islice(self._off_binding_cycles(), iteration, None), None)
                if cycle is None:
                    raise IndexError(f"Off-binding iteration {iteration} is out of range")
                start, end, _ = cycle
                rows = islice(rows, start, end + 1)
            times = []
            counts = []
            for _, time, count, _ in rows:
                times.append(time)
                counts.append(count)
        else:
            if iteration is not None:
                raise ValueError("An off-binding occupancy CSV with cycle markers is required")
            chain_length = self.trajectory.get_length()
            initial_occupancy = operator.index(initial_occupancy)
            if initial_occupancy < 0:
                raise ValueError("Initial occupancy must be nonnegative")
            times = [0.0]
            counts = [initial_occupancy]
            run_time = self.trajectory.get_runtime()
            self.trajectory.init_iterator()
            while self.trajectory.has_next():
                line = self.trajectory.next_line()
                time = self._event_time(line)
                if not math.isfinite(time) or not times[-1] <= time <= run_time:
                    raise ValueError("Event times must be ordered and within runtime")
                edit = line[2]
                count = counts[-1]
                if edit == "BIND_NS":
                    count += 1
                elif edit == "UNBIND_NS":
                    count -= 1
                if count < 0:
                    raise ValueError("Negative occupancy in event trajectory. Check initial_occupancy.")
                times.append(time)
                counts.append(count)

            if times[-1] < run_time:
                times.append(run_time)
                counts.append(counts[-1])

        if chain_length is None or chain_length <= 0:
            raise ValueError("A positive chain length is required to plot bound fraction")
        return times, np.asarray(counts, dtype=float) / chain_length

    def _off_binding_cycles(self):
        """Yield inclusive sample bounds and elapsed off-binding time per cycle."""
        if self.on_binding_time is None:
            raise ValueError("An off-binding occupancy CSV with cycle markers is required")

        start = 0
        switch_time = None
        for row_index, time, count, phase in self._occupancy_rows(markers_only=True):
            if phase == "binding_off" and switch_time is None:
                switch_time = time
            elif phase == "empty" and switch_time is not None and count == 0:
                yield start, row_index, time - switch_time
                start = row_index
                switch_time = None
            else:
                raise ValueError("Invalid off-binding cycle markers")
        if switch_time is not None:
            raise ValueError("The final off-binding cycle did not reach zero occupancy")

    def off_binding_empty_times(self):
        """Return elapsed times from binding-off to empty, in cycle order."""
        if self._native is not None:
            return self._native.get_off_binding_empty_times()
        return np.fromiter((duration for _, _, duration in self._off_binding_cycles()), dtype=float)

    def plot_off_binding_empty_times(
        self,
        bins=30,
        figsize=(6, 4),
        log_scale=False,
        filename="off_binding_empty_times.png",
        *,
        show=True,
        x_lim=None,
        y_lim=None,
        theoretical_density=None,
    ):
        """Plot off-binding durations, optionally overlaying a callable density."""
        durations = self.off_binding_empty_times()
        self._plot_holding_times(
            durations,
            title="Time to empty after binding is disabled",
            bins=bins,
            figsize=figsize,
            rate=None,
            log_scale=log_scale,
            filename=filename,
            xlabel="Time to empty (s)",
            show=show,
            x_lim=x_lim,
            y_lim=y_lim,
            theoretical_density=theoretical_density,
        )
        return durations

    def _num_states(self):
        """Return FREE plus the NS/S states for every protein and side."""
        return (
            1
            + 2
            * self.trajectory.get_num_proteins()
            * self.trajectory.get_num_sides()
        )

    def _state_label(self, state_id):
        if state_id == 0:
            return "Free"

        num_sides = self.trajectory.get_num_sides()
        num_proteins = self.trajectory.get_num_proteins()
        states_per_binding_type = num_sides * num_proteins

        state_offset = state_id - 1
        if state_offset < states_per_binding_type:
            binding_type = "NS"
        else:
            binding_type = "S"
            state_offset -= states_per_binding_type

        protein = state_offset // num_sides + 1
        side = state_offset % num_sides + 1
        return f"Protein {protein}, {binding_type}, side {side}"

    def _protein_for_state(self, state_id):
        """Return the 1-based protein ID encoded in a non-free state ID."""
        if state_id == 0:
            return None

        num_sides = self.trajectory.get_num_sides()
        states_per_binding_type = (
            num_sides * self.trajectory.get_num_proteins()
        )
        state_offset = (state_id - 1) % states_per_binding_type
        return state_offset // num_sides + 1

    def _normalize_protein_widths(self, protein_widths):
        """Return a {protein_id: width} mapping for every protein type."""
        num_proteins = self.trajectory.get_num_proteins()

        if protein_widths is None:
            widths = {
                protein_id: 1
                for protein_id in range(1, num_proteins + 1)
            }
        elif isinstance(protein_widths, Mapping):
            expected_ids = set(range(1, num_proteins + 1))
            provided_ids = set(protein_widths)
            if provided_ids != expected_ids:
                raise ValueError(
                    "protein_widths mapping must contain exactly the 1-based "
                    f"protein IDs {sorted(expected_ids)}"
                )
            widths = dict(protein_widths)
        elif isinstance(protein_widths, Sequence) and not isinstance(
            protein_widths,
            (str, bytes),
        ):
            if len(protein_widths) != num_proteins:
                raise ValueError(
                    "protein_widths must contain one width per protein; "
                    f"expected {num_proteins}, got {len(protein_widths)}"
                )
            widths = {
                protein_id: width
                for protein_id, width in enumerate(protein_widths, start=1)
            }
        else:
            raise TypeError(
                "protein_widths must be a sequence or a mapping from "
                "1-based protein IDs to widths"
            )

        for protein_id, width in widths.items():
            if isinstance(width, bool) or not isinstance(width, int) or width < 1:
                raise ValueError(
                    f"Width for protein {protein_id} must be a positive integer"
                )

        return widths

    def _expand_state_for_widths(self, state, protein_widths):
        """Expand head-only trajectory states over each protein's footprint."""
        expanded_state = [0] * len(state)

        for head_index, state_id in enumerate(state):
            if state_id == 0:
                continue

            protein_id = self._protein_for_state(state_id)
            width = protein_widths[protein_id]
            footprint_end = head_index + width
            if footprint_end > len(state):
                raise ValueError(
                    f"Protein {protein_id} at head index {head_index} with "
                    f"width {width} extends beyond trajectory length {len(state)}"
                )

            for occupied_index in range(head_index, footprint_end):
                existing_state = expanded_state[occupied_index]
                if existing_state != 0:
                    existing_protein = self._protein_for_state(existing_state)
                    raise ValueError(
                        f"Protein footprints overlap at index {occupied_index}: "
                        f"proteins {existing_protein} and {protein_id}"
                    )
                expanded_state[occupied_index] = state_id

        return expanded_state

    def _default_palette(self):
        """Assign a distinct color to every state in the trajectory schema."""
        num_states = self._num_states()
        palette = {0: "white"}

        # Sample a continuous map so the palette also works when there are more
        # protein/side combinations than the categorical maps contain.
        color_map = plt.get_cmap("turbo")
        for state_id in range(1, num_states):
            fraction = (state_id - 1) / max(num_states - 2, 1)
            palette[state_id] = color_map(fraction)

        return palette

    def _complete_palette(self, palette):
        if palette is None:
            return self._default_palette()

        if not isinstance(palette, Mapping):
            raise TypeError("palette must be a mapping from state IDs to colors")

        # A partial custom palette remains supported. Unspecified valid states
        # are gray instead of being omitted from the pcolormesh normalization.
        return {
            state_id: palette.get(state_id, "gray")
            for state_id in range(self._num_states())
        }

    def _add_state_legend(self, ax, palette):
        handles = [
            Patch(
                facecolor=palette[state_id],
                edgecolor="black",
                linewidth=0.3,
                label=self._state_label(state_id),
            )
            for state_id in range(self._num_states())
        ]
        ax.legend(
            handles=handles,
            title="State",
            bbox_to_anchor=(1.02, 1),
            loc="upper left",
            borderaxespad=0,
        )

    @staticmethod
    def _event_time(line):
        if len(line) < 5:
            raise ValueError(
                "Expected CSV row with five columns: "
                "time,index,edit,protein,side"
            )
        return float(line[0])

    def visualize_blockwise(
        self,
        palette=None,
        protein_widths=None,
        show_legend=True,
    ):
        """
        if self._native is not None:
            return self.visualize_blockwise_fast(
                palette=palette, filename=None, show_legend=show_legend,
                protein_widths=protein_widths,
            )
        Draw a trajectory, expanding each protein head over its physical width.

        protein_widths may be a sequence ordered by protein ID (for example,
        [1, 3]) or a mapping with 1-based protein IDs ({1: 1, 2: 3}).
        When omitted, every protein has width 1.
        """
        length = self.trajectory.get_length()
        run_time = self.trajectory.get_runtime()
        palette = self._complete_palette(palette)
        protein_widths = self._normalize_protein_widths(protein_widths)
        state = [0] * length

        fig, ax = plt.subplots(figsize=(14, 2))
        current_time = 0.0
        self.trajectory.init_iterator()

        while self.trajectory.has_next():
            line = self.trajectory.next_line()
            time = self._event_time(line)
            holding_time = time - current_time

            # Draw the state occupied during [current_time, time), then apply
            # the event. applyEdit decodes its protein and side fields.
            display_state = self._expand_state_for_widths(
                state,
                protein_widths,
            )
            for index, state_id in enumerate(display_state):
                ax.add_patch(
                    Rectangle(
                        (current_time, index),
                        holding_time,
                        1,
                        facecolor=palette[state_id],
                        edgecolor="black",
                        linewidth=0.2,
                    )
                )

            self.trajectory.applyEdit(line, state)
            current_time = time

        if current_time < run_time:
            display_state = self._expand_state_for_widths(
                state,
                protein_widths,
            )
            for index, state_id in enumerate(display_state):
                ax.add_patch(
                    Rectangle(
                        (current_time, index),
                        run_time - current_time,
                        1,
                        facecolor=palette[state_id],
                        edgecolor="black",
                        linewidth=0.2,
                    )
                )

        ax.set_xlim(0, run_time)
        ax.set_ylim(length, 0)
        ax.set_xlabel("Time")
        ax.set_ylabel("")
        ax.set_title("Blockwise Multi-Protein Trajectory")
        if show_legend:
            self._add_state_legend(ax, palette)

        fig.tight_layout()
        plt.show()
        return fig, ax

    def visualize_blockwise_fast(
        self,
        palette=None,
        filename="trajectory.png",
        show_legend=True,
        protein_widths=None,
        time_range=None,
        *,
        show=True,
        iteration=None,
    ):
        """
        Render a trajectory matrix over a specified time interval.

        With native off-binding results, specify iteration to render one
        recorded cycle. Without a time range or iteration, renders the
        entire recorded trajectory.

        protein_widths may be a sequence ordered by protein ID or a
        mapping with 1-based protein IDs.
        """
        length = self.trajectory.get_length()
        run_time = (self._native.get_recorded_runtime() if self._native is not None
                    else self.trajectory.get_runtime())

        if iteration is not None:
            if self._native is None:
                raise ValueError("Selecting a state-matrix iteration requires native trajectory data")
            if time_range is not None:
                raise ValueError("Specify iteration or time_range, not both")
            time_range = self._native.get_iteration_time_range(iteration)

        if time_range is None:
            time_start, time_end = 0.0, run_time
        else:
            time_start, time_end = time_range
            if not (0 <= time_start <= time_end <= run_time):
                raise ValueError(
                    f"time_range must lie within the recorded trajectory (0 <= start <= end <= {run_time})"
                )

        palette = self._complete_palette(palette)
        x_edges, matrix = self.get_state_matrix(time_start, time_end, protein_widths)

        num_states = self._num_states()
        colors = [palette[state_id] for state_id in range(num_states)]
        color_map = ListedColormap(colors)
        norm = BoundaryNorm(
            np.arange(num_states + 1) - 0.5,
            color_map.N
        )

        fig, ax = plt.subplots(figsize=(14, 3))

        y_edges = np.arange(length + 1)

        if matrix.size:
            ax.pcolormesh(
                x_edges, y_edges, matrix, cmap=color_map, norm=norm,
                shading="flat", edgecolors="none",
            )
        if time_end > time_start:
            ax.set_xlim(time_start, time_end)
        if length:
            ax.set_ylim(length, 0)

        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Position")

        ax.set_yticks(np.arange(length) + 0.5)
        ax.set_yticklabels(np.arange(1, length + 1))

        ax.set_title("Blockwise Multi-Protein Trajectory")

        if show_legend:
            self._add_state_legend(ax, palette)

        fig.tight_layout()

        if filename is not None:
            os.makedirs("figures", exist_ok=True)
            save_path = os.path.join("figures", filename)
            fig.savefig(save_path, dpi=300, bbox_inches="tight")
            print(f"Figure saved to {save_path}")

        if show:
            plt.show()
        return fig, ax

    def get_state_matrix(self, time_start=0.0, time_end=None, protein_widths=None):
        length = self.trajectory.get_length()
        run_time = (self._native.get_recorded_runtime() if self._native is not None
                    else self.trajectory.get_runtime())
        if time_end is None:
            time_end = run_time
        if not 0 <= time_start <= time_end <= run_time:
            raise ValueError("Expected 0 <= start <= end <= recorded runtime")
        if self._native is not None:
            widths = []
            if protein_widths is not None:
                by_id = self._normalize_protein_widths(protein_widths)
                widths = [by_id[i + 1] for i in range(len(by_id))]
            return self._native.get_state_matrix(time_start, time_end, protein_widths=widths)
        protein_widths = self._normalize_protein_widths(protein_widths)

        state = [0] * length

        # Store only intervals inside the requested time range
        states = []
        times = [time_start]

        self.trajectory.init_iterator()

        while self.trajectory.has_next():
            line = self.trajectory.next_line()
            event_time = self._event_time(line)

            # Ignore intervals before time_start,
            # but apply edits to reconstruct the correct state.
            if event_time <= time_start:
                self.trajectory.applyEdit(line, state)
                continue

            # Determine the end of the current holding interval
            interval_end = min(event_time, time_end)

            if interval_end > times[-1]:
                states.append(
                    self._expand_state_for_widths(
                        state,
                        protein_widths,
                    )
                )
                times.append(interval_end)

            # Stop once the requested interval is complete
            if event_time >= time_end:
                break

            # Apply the event and continue
            self.trajectory.applyEdit(line, state)

        # Include the final holding interval if necessary
        if times[-1] < time_end:
            states.append(
                self._expand_state_for_widths(
                    state,
                    protein_widths,
                )
            )
            times.append(time_end)

        # Construct matrix only from selected intervals
        matrix = np.asarray(states, dtype=int).reshape(len(states), length).T
        return np.asarray(times), matrix

    def holding_time_visualization(
        self,
        stateIndex,
        bins=20,
        figsize=(5, 4),
        rate=None,
        log_scale=False,
        filename="holding_time.png",
        *,
        x_lim=None,
        y_lim=None,
        theoretical_density=None,
    ):
        """Plot single-protein visits, optionally overlaying a callable density."""
        holding_times = self.get_holding_times(stateIndex)

        label = self._state_label(stateIndex)
        print(f"Average holding time for {label}: {self._average(holding_times)}")
        self._plot_holding_times(
            holding_times,
            title=f"Holding Time Distribution for {label}",
            bins=bins,
            figsize=figsize,
            rate=rate,
            log_scale=log_scale,
            filename=filename or f"holding_time_state_{stateIndex}.png",
            x_lim=x_lim,
            y_lim=y_lim,
            theoretical_density=theoretical_density,
        )
        return holding_times

    def get_holding_times(self, stateIndex):
        if self._native is not None:
            return self._native.get_holding_times(stateIndex)
        if stateIndex < 0 or stateIndex >= self._num_states():
            raise ValueError(
                f"stateIndex must be between 0 and {self._num_states() - 1}"
            )

        holding_times = []
        length = self.trajectory.get_length()
        run_time = self.trajectory.get_runtime()
        state = [0] * length
        current_time = 0.0

        self.trajectory.init_iterator()
        while self.trajectory.has_next():
            line = self.trajectory.next_line()
            time = self._event_time(line)
            occupied_indices = np.flatnonzero(state)

            if stateIndex == 0 and occupied_indices.size == 0:
                holding_times.append(time - current_time)
            elif occupied_indices.size == 1:
                protein_index = int(occupied_indices[0])
                if (
                    state[protein_index] == stateIndex
                    and protein_index not in {0, length - 1}
                ):
                    holding_times.append(time - current_time)

            self.trajectory.applyEdit(line, state)
            current_time = time

        # Account for the final state, which persists until the declared runtime.
        if current_time < run_time:
            occupied_indices = np.flatnonzero(state)
            if stateIndex == 0 and occupied_indices.size == 0:
                holding_times.append(run_time - current_time)
            elif occupied_indices.size == 1:
                protein_index = int(occupied_indices[0])
                if (
                    state[protein_index] == stateIndex
                    and protein_index not in {0, length - 1}
                ):
                    holding_times.append(run_time - current_time)
        return holding_times

    def holding_time_for_exact_state(
        self,
        target_state,
        bins=20,
        figsize=(5, 4),
        rate=None,
        log_scale=False,
        filename="holding_time_exact_state.png",
        *,
        x_lim=None,
        y_lim=None,
        theoretical_density=None,
    ):
        """Plot exact-state holding times, optionally overlaying a callable density."""
        target_state = list(target_state)
        holding_times = self.get_holding_times_for_exact_state(target_state)

        print(f"Target state: {target_state}")
        print(f"Average holding time: {self._average(holding_times)}")
        self._plot_holding_times(
            holding_times,
            title=f"Holding Time Distribution for State {target_state}",
            bins=bins,
            figsize=figsize,
            rate=rate,
            log_scale=log_scale,
            filename=filename,
            x_lim=x_lim,
            y_lim=y_lim,
            theoretical_density=theoretical_density,
        )
        return holding_times

    def get_holding_times_for_exact_state(self, target_state):
        if self._native is not None:
            return self._native.get_holding_times_for_exact_state(target_state)
        length = self.trajectory.get_length()
        run_time = self.trajectory.get_runtime()
        target_state = list(target_state)

        if len(target_state) != length:
            raise ValueError("target_state must match trajectory length")

        invalid_ids = [
            state_id
            for state_id in target_state
            if state_id < 0 or state_id >= self._num_states()
        ]
        if invalid_ids:
            raise ValueError(
                "target_state contains invalid state IDs: "
                f"{sorted(set(invalid_ids))}"
            )

        holding_times = []
        state = [0] * length
        current_time = 0.0
        self.trajectory.init_iterator()

        while self.trajectory.has_next():
            line = self.trajectory.next_line()
            time = self._event_time(line)
            if state == target_state:
                holding_times.append(time - current_time)

            self.trajectory.applyEdit(line, state)
            current_time = time

        if current_time < run_time and state == target_state:
            holding_times.append(run_time - current_time)
        return holding_times

    @staticmethod
    def _average(values):
        return float(np.mean(values)) if len(values) else 0.0

    @staticmethod
    def _plot_holding_times(
        holding_times,
        title,
        bins,
        figsize,
        rate,
        log_scale,
        filename,
        *,
        xlabel="Holding time",
        show=True,
        x_lim=None,
        y_lim=None,
        theoretical_density=None,
    ):
        """Render durations and evaluate the optional density on a NumPy array of x values."""
        fig, ax = plt.subplots(figsize=figsize)
        if len(holding_times):
            ax.hist(
                holding_times,
                bins=bins,
                density=True,
                alpha=0.6,
                edgecolor="black",
                label="Simulated holding times",
            )

        if log_scale:
            ax.set_yscale("log")

        if x_lim is not None:
            ax.set_xlim(x_lim)
        if y_lim is not None:
            ax.set_ylim(y_lim)

        if theoretical_density is not None:
            left, right = ax.get_xlim()
            if x_lim is None:
                left = max(left, 0.0)
            x = np.linspace(left, right, 300)
            ax.plot(
                x,
                theoretical_density(x),
                linestyle="--",
                linewidth=2,
                label="Theoretical density",
                scalex=False,
            )
        elif rate is not None and len(holding_times):
            x = np.linspace(0, max(holding_times), 300)
            ax.plot(
                x,
                rate * np.exp(-rate * x),
                linewidth=2,
                label=f"Exp(λ={rate})",
            )

        ax.set_xlabel(xlabel)
        ax.set_ylabel("Density")
        ax.set_title(title)
        if len(holding_times) or theoretical_density is not None:
            ax.legend()

        fig.tight_layout()
        if filename is not None:
            os.makedirs("figures", exist_ok=True)
            save_path = os.path.join("figures", filename)
            fig.savefig(save_path, dpi=300)
            print(f"Figure saved to {save_path}")
        if show:
            plt.show()

    def test(self):
        """Print and apply the first ten multi-protein events."""
        length = self.trajectory.get_length()
        state = [0] * length
        current_time = 0.0
        self.trajectory.init_iterator()

        for _ in range(10):
            if not self.trajectory.has_next():
                break
            line = self.trajectory.next_line()
            time = self._event_time(line)
            print(f"Processing line: {line}")
            print(f"Current time: {current_time}, State: {state}")
            self.trajectory.applyEdit(line, state)
            current_time = time

    def get_stationary_prob(self, target_state, burn_in=0.0):
        """
        if self._native is not None:
            return self._native.get_stationary_prob(target_state, burn_in)
        Estimate the stationary probabilities of an exact target state
        and the completely free state.

        Returns:
            (target_prob, free_prob)
        """
        length = self.trajectory.get_length()
        run_time = self.trajectory.get_runtime()
        target_state = list(target_state)
        free_state = [0] * length

        if len(target_state) != length:
            raise ValueError("target_state must match trajectory length")

        if any(s < 0 or s >= self._num_states() for s in target_state):
            raise ValueError("target_state contains invalid state IDs")

        if not 0 <= burn_in < run_time:
            raise ValueError("burn_in must be between 0 and run_time")

        state = [0] * length
        current_time = 0.0

        target_time = 0.0
        free_time = 0.0

        self.trajectory.init_iterator()

        while self.trajectory.has_next():
            line = self.trajectory.next_line()
            time = self._event_time(line)

            # Only count time after burn-in
            dt = max(0.0, time - max(current_time, burn_in))

            if state == target_state:
                target_time += dt

            if state == free_state:
                free_time += dt

            self.trajectory.applyEdit(line, state)
            current_time = time

        # Account for the final state
        dt = max(0.0, run_time - max(current_time, burn_in))

        if state == target_state:
            target_time += dt

        if state == free_state:
            free_time += dt

        total_time = run_time - burn_in

        target_prob = target_time / total_time
        free_prob = free_time / total_time

        print(f"Stationary probability of target state: {target_prob}")
        print(f"Stationary probability of free state: {free_prob}")

        return target_prob, free_prob


    def off_binding_experiment(
        self,
        sample_length=1000,
        bins=30,
        figsize=(6, 4),
        log_scale=False,
        filename="multi_tf_off_binding.png",
        *,
        x_lim=None,
        y_lim=None,
        theoretical_density=None,
    ):
        """
        Sample full protein-binding durations at regularly spaced switch times.

        A binding episode begins when a protein enters the DNA from the free
        state and ends when that protein leaves the DNA.

        Sliding left/right, switching between NS and S, or changing sides
        does NOT end the binding episode.

        At each switch point, record every currently bound protein's episode.
        Once its unbinding time is known, collect the FULL duration:

            holding_time = unbinding_time - binding_time

        The same episode is sampled multiple times if it overlaps multiple
        switch points. This produces length-biased sampling.

        Optionally overlay a callable theoretical density evaluated at the
        displayed x values.

        Returns:
            holding_times:
                List of full binding durations, one per sampled protein.

            sample_records:
                List of dictionaries with:
                    switch_time
                    index
                    protein_id
                    binding_time
                    unbinding_time
                    holding_time
        """
        holding_times, sample_records = self.sample_binding_episodes(sample_length)

        # ------------------------------------------------------------
        # STEP 6: Plot the histogram.
        #
        # Each observation represents the full duration of a binding
        # episode overlapping a switch point.
        #
        # Repeated episodes are intentionally NOT deduplicated.
        # ------------------------------------------------------------

        print(f"Switch spacing: {sample_length}")
        print(f"Number of sampled holding times: {len(holding_times)}")
        print(f"Average holding time: {self._average(holding_times)}")

        self._plot_holding_times(
            holding_times,
            title="Multi-TF Off-Binding Holding Time Distribution",
            bins=bins,
            figsize=figsize,
            rate=None,
            log_scale=log_scale,
            filename=filename,
            x_lim=x_lim,
            y_lim=y_lim,
            theoretical_density=theoretical_density,
        )

        return holding_times, sample_records

    def sample_binding_episodes(self, sample_length=1000):
        """Compute length-biased samples without rendering a histogram."""
        if self._native is not None:
            return self._native.sample_binding_episodes(sample_length)

        if sample_length <= 0:
            raise ValueError("sample_length must be positive")

        length = self.trajectory.get_length()
        run_time = self.trajectory.get_runtime()

        # The trajectory stores protein heads, not expanded footprints.
        # state[i] == 0 means no protein head at index i.
        state = [0] * length

        # Active binding episodes indexed by the current head position.
        #
        # Each episode object is preserved when its protein slides, allowing
        # us to retain the original binding time.
        #
        # Example:
        # active[4] = {
        #     "protein_id": 1,
        #     "binding_time": 12.5,
        #     "unbinding_time": None
        # }
        active = {}

        # Each sampled record stores a reference to an episode.
        # Its unbinding time will be filled in later.
        sampled = []

        # First switch point is sample_length, as in the single-TF code.
        next_switch = sample_length

        def sample_current_proteins(switch_time):
            """
            Sample all protein heads currently bound at this switch time.

            Store references to their binding episodes so that the final
            unbinding times can be retrieved after processing the trajectory.
            """
            for index, episode in active.items():
                sampled.append({
                    "switch_time": switch_time,
                    "index": index,
                    "episode": episode,
                })

        # Initialize the event iterator.
        self.trajectory.init_iterator()

        previous_time = 0.0

        while self.trajectory.has_next():

            line = self.trajectory.next_line()
            event_time = self._event_time(line)

            if event_time < previous_time or event_time > run_time:
                raise ValueError("Event times must be ordered and within runtime")

            # ------------------------------------------------------------
            # STEP 1: Sample switch points BEFORE the current event.
            #
            # The current 'active' dictionary represents the proteins
            # bound throughout [previous_time, event_time).
            #
            # Therefore every switch point strictly before event_time
            # sees these proteins in their current positions.
            # ------------------------------------------------------------

            while next_switch < event_time and next_switch < run_time:

                sample_current_proteins(next_switch)

                next_switch += sample_length

            # ------------------------------------------------------------
            # STEP 2: Reconstruct the state after the event.
            # ------------------------------------------------------------

            old_state = state.copy()

            self.trajectory.applyEdit(line, state)

            # Identify all protein heads removed and added by the event.
            #
            # A change from one nonzero state ID to another nonzero state ID
            # at the same index counts as both a removal and an addition.
            # We will recognize that as continued binding below.
            removed = [
                i for i in range(length)
                if old_state[i] != 0 and old_state[i] != state[i]
            ]

            added = [
                i for i in range(length)
                if state[i] != 0 and old_state[i] != state[i]
            ]

            # ------------------------------------------------------------
            # STEP 3: Classify the event.
            #
            # Since a Gillespie event represents one transition, we expect
            # at most one removed head and one added head.
            # ------------------------------------------------------------

            if len(removed) > 1 or len(added) > 1:
                raise ValueError(
                    f"Unexpected multi-head event at time {event_time}: "
                    f"removed={removed}, added={added}"
                )

            if len(removed) == 0 and len(added) == 1:

                # BINDING:
                # A new protein head appeared without another disappearing.
                #
                # Begin a new binding episode at this event time.

                index = added[0]
                protein_id = self._protein_for_state(state[index])

                active[index] = {
                    "protein_id": protein_id,
                    "binding_time": event_time,
                    "unbinding_time": None,
                }

            elif len(removed) == 1 and len(added) == 0:

                # UNBINDING:
                # A protein head disappeared without appearing elsewhere.
                #
                # This is the actual end of its binding episode.

                index = removed[0]

                episode = active.pop(index)

                episode["unbinding_time"] = event_time

            elif len(removed) == 1 and len(added) == 1:

                # SLIDING OR INTERNAL STATE CHANGE:
                #
                # A protein head disappeared at one location/state and
                # appeared at another location/state in the same event.
                #
                # This is NOT an unbinding event.
                #
                # Move the existing episode object to the new position
                # without changing its original binding_time.

                old_index = removed[0]
                new_index = added[0]

                old_protein_id = self._protein_for_state(
                    old_state[old_index]
                )
                new_protein_id = self._protein_for_state(
                    state[new_index]
                )

                # A slide or internal transition must preserve protein type.
                if old_protein_id != new_protein_id:
                    raise ValueError(
                        f"Protein type changed at time {event_time}: "
                        f"{old_protein_id} -> {new_protein_id}"
                    )

                episode = active.pop(old_index)

                active[new_index] = episode

            # If both lists are empty, the event did not alter any head
            # state. The active binding episodes remain unchanged.

            previous_time = event_time

        # ------------------------------------------------------------
        # STEP 4: Handle switch points after the final recorded event.
        #
        # The reconstructed final state persists until run_time.
        # ------------------------------------------------------------

        while next_switch < run_time:

            sample_current_proteins(next_switch)

            next_switch += sample_length

        # ------------------------------------------------------------
        # STEP 5: Extract the full holding time of every sampled episode.
        #
        # The episode dictionaries now contain unbinding_time if the
        # protein unbound before the trajectory ended.
        #
        # If the protein is still bound at run_time, its full duration
        # is unknown, so exclude it (right-censored observation).
        # ------------------------------------------------------------

        holding_times = []
        sample_records = []

        for record in sampled:

            episode = record["episode"]

            binding_time = episode["binding_time"]
            unbinding_time = episode["unbinding_time"]

            if unbinding_time is None:
                continue

            holding_time = unbinding_time - binding_time

            holding_times.append(holding_time)

            sample_records.append({
                "switch_time": record["switch_time"],
                "index": record["index"],
                "protein_id": episode["protein_id"],
                "binding_time": binding_time,
                "unbinding_time": unbinding_time,
                "holding_time": holding_time,
            })
        return holding_times, sample_records

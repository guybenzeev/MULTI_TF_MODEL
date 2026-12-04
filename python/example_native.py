"""Configure, simulate, and plot trajectories with no intermediate CSV files."""

import matplotlib.pyplot as plt
import numpy as np
import multitf
from Visualize_Multi_Trajectory import Visualize_Multi_Trajectory


def main():
    length = 64
    protein = multitf.CoopTF(bind_ns_rate=0.2, unbind_ns_rate=1.0, slide_rate=1.0,
                            theta_b=0.5, theta_s=0.5, w=2.0, width=2)
    sequence = np.full(length, 0.01, dtype=np.float32)
    sequence[length // 2] = 0.35
    chain = multitf.MultiTFMarkovChain(length, multitf.SingleStrandTopo([protein]), sequence)
    chain.set_seed(42)
    chain.run_simulation(100.0)

    analysis = multitf.TrajectoryAnalysis(chain)
    visualizer = Visualize_Multi_Trajectory(analysis)
    visualizer.plot_occupancy(show=False)
    visualizer.visualize_blockwise_fast(time_range=(20.0, 26.0), filename=None, show=False)
    target = analysis.get_state_at(30.0)
    print("Target and free probabilities", analysis.get_stationary_prob(target, burn_in=10.0))
    print("Free holding intervals", analysis.get_holding_times(0).size)
    durations, records = analysis.sample_binding_episodes(sample_length=2.5)
    print("Uncensored samples", durations.size, "record fields", records.dtype.names)

    chain.parallel_off_binding_test(on_binding_time=10, iterations=20, num_threads=4)
    washout = Visualize_Multi_Trajectory(multitf.TrajectoryAnalysis(chain))
    washout.plot_occupancy(iteration=0, show=False)
    washout.plot_off_binding_empty_times(filename=None, show=False)
    plt.show()


if __name__ == "__main__":
    main()

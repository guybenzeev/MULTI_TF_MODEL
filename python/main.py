from pathlib import Path

import matplotlib.pyplot as plt

from Visualize_Multi_Trajectory import Visualize_Multi_Trajectory


def main() -> None:
    csv_path = Path(__file__).resolve().parent.parent / "data" / "occupancy2.csv"
    visualizer = Visualize_Multi_Trajectory.from_occupancy_csv(csv_path)
    visualizer.plot_occupancy(iteration=0, show=False)
    visualizer.plot_off_binding_empty_times(filename=None, show=False)
    plt.show()


if __name__ == "__main__":
    main()

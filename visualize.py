
import matplotlib.pyplot as plt


def plot_structure(prob, coords, filename, title="Protein Structure"):
    fig = plt.figure(figsize=(8, 6))

    if prob.dim == 2:
        ax = fig.add_subplot(111)

        # Use only x and y; ignore z if coordinates contain it.
        x = [p[0] for p in coords]
        y = [p[1] for p in coords]

        ax.plot(x, y, "-o", linewidth=2, markersize=8)

        for i, (px, py) in enumerate(zip(x, y)):
            ax.annotate(
                str(i + 1),
                (px, py),
                xytext=(5, 5),
                textcoords="offset points"
            )

        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.set_aspect("equal")
        ax.grid(True)

    elif prob.dim == 3:
        ax = fig.add_subplot(111, projection="3d")

        x = [p[0] for p in coords]
        y = [p[1] for p in coords]
        z = [p[2] for p in coords]

        ax.plot(x, y, z, "-o", linewidth=2, markersize=8)

        for i, (px, py, pz) in enumerate(coords):
            ax.text(px, py, pz, str(i + 1))

        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.set_zlabel("Z")

    else:
        raise ValueError("Dimension must be 2 or 3.")

    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


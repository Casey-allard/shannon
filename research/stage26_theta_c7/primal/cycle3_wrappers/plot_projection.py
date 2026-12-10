"""Compare the projected binary cube edges with the seven-letter channel edges."""

from itertools import combinations, product
from math import cos, pi, sin, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def draw_edge(axis, a, b, color):
    axis.plot([a[0], b[0]], [a[1], b[1]], color=color, lw=2, zorder=1)


def draw_node(axis, position, label, color, width=1120):
    axis.scatter(*position, s=width, color=color, zorder=2)
    axis.annotate(label, position, ha="center", va="center", fontsize=11,
                  color="white", weight="bold", zorder=3)


def main():
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 4.15))
    corners = list(product((0, 1), repeat=3))
    points = {v: ((v[0] - v[1]) / sqrt(2), (v[0] + v[1] - 2*v[2]) / sqrt(6))
              for v in corners}
    for a, b in combinations(corners, 2):
        if sum(x != y for x, y in zip(a, b)) == 1:
            draw_edge(left, points[a], points[b], "#789091")
    for v in corners:
        if sum(v) in (1, 2):
            draw_node(left, points[v], "".join(map(str, v)), "#346565")
    draw_node(left, (0, 0), "000\n111", "#9a572f", 1360)
    left.set_title("Cube viewed along its diagonal", fontsize=13)

    rim = [(sqrt(2/3)*cos(pi/2+2*pi*i/7), sqrt(2/3)*sin(pi/2+2*pi*i/7))
           for i in range(7)]
    for i in range(7):
        draw_edge(right, rim[i], rim[(i+1) % 7], "#789091")
    for i, point in enumerate(rim):
        draw_node(right, point, str(i), "#346565", 840)
    right.set_title("Confusable pairs in one use of C₇", fontsize=13)
    for axis in (left, right):
        axis.set(xlim=(-1.12, 1.12), ylim=(-1.06, 1.08), aspect="equal")
        axis.axis("off")
    fig.tight_layout()
    fig.savefig(Path(__file__).with_name("cube_projection.png"), dpi=145,
                bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()

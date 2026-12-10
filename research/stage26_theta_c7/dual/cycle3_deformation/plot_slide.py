"""Draw the simultaneous B, E, H move from the ten-square packing."""
from itertools import product
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Rectangle
from check_slides import contact_graphs, reachability


def main():
    words = [((7*k//10) % 7, (21*k//10) % 7) for k in range(10)]
    moved = {1, 4, 7}
    assert reachability(contact_graphs(words)[0])[1] == sum(1 << i for i in moved)
    figure, axis = plt.subplots(figsize=(4.8, 4.7), dpi=95, layout='constrained')
    axis.set(xlim=(0, 7), ylim=(0, 7), aspect='equal', xticks=range(8), yticks=range(8))
    axis.set_xlabel('First coordinate')
    axis.set_ylabel('Second coordinate')
    axis.set_title('Three squares slide together', weight='bold', pad=9)
    axis.grid(color='#e9edf0', linewidth=0.7)
    axis.set_axisbelow(True)
    artists = []
    for i, (x, y) in enumerate(words):
        for dx, dy in product((-7, 0), repeat=2):
            color = '#e9a34c' if i in moved else '#b6d7d4'
            rect = Rectangle((x+dx, y+dy), 2, 2, facecolor=color, edgecolor='white', linewidth=1.5)
            axis.add_patch(rect)
            label = axis.text(x+dx+1, y+dy+1, chr(65+i), ha='center', va='center',
                              color='#173748', weight='bold', clip_on=True)
            artists.append((i, x+dx, y+dy, rect, label))

    def draw(shift):
        for i, x, y, rect, label in artists:
            left = x + (shift if i in moved else 0)
            rect.set_x(left)
            label.set_position((left+1, y+1))

    positions = [0]*5 + [k/16 for k in range(17)] + [1]*7 + [k/16 for k in reversed(range(17))] + [0]*5
    animation = FuncAnimation(figure, draw, frames=positions, repeat=True)
    animation.save(Path(__file__).with_name('three_square_slide.gif'), writer=PillowWriter(fps=12))
    plt.close(figure)


if __name__ == '__main__':
    main()

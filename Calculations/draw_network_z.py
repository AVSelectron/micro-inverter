import os
import math
import matplotlib.pyplot as plt

plt.rcParams['figure.figsize'] = (10, 3)
fig, ax = plt.subplots()
ax.axis('off')
ax.set_aspect('equal')


def draw_line(x0, y0, x1, y1, **kwargs):
    ax.plot([x0, x1], [y0, y1], color='k', linewidth=2, **kwargs)


def draw_inductor(x_start, x_end, y, turns=4, label=''):
    length = x_end - x_start
    spacing = length / (turns * 2)
    draw_line(x_start - spacing, y, x_start, y)
    x = x_start
    for _ in range(turns):
        theta_vals = [i * math.pi / 40 for i in range(41)]
        radius = spacing
        x_vals = [x + radius * (1 - math.cos(theta)) for theta in theta_vals]
        y_vals = [y + radius * math.sin(theta) for theta in theta_vals]
        ax.plot(x_vals, y_vals, color='k', linewidth=2)
        x += 2 * radius
    draw_line(x, y, x_end + spacing, y)
    ax.text((x_start + x_end) / 2, y + 0.4, label, ha='center')


def draw_capacitor(x_center, y, gap=0.15, label=''):
    draw_line(x_center - 0.5, y, x_center - gap, y)
    draw_line(x_center + gap, y, x_center + 0.5, y)
    ax.plot([x_center - gap, x_center - gap], [y - 0.4, y + 0.4], color='k', linewidth=2)
    ax.plot([x_center + gap, x_center + gap], [y - 0.4, y + 0.4], color='k', linewidth=2)
    ax.text(x_center, y + 0.6, label, ha='center')


y_main = 0
x_cursor = 0

for label in ['L_{lt}', 'L_{fb}', 'L_{f1}']:
    draw_inductor(x_cursor, x_cursor + 1, y_main, label=label)
    x_cursor += 1

node_x = x_cursor + 0.3
ax.plot([x_cursor, node_x], [y_main, y_main], color='k', linewidth=2)

y_upper = 1.5
y_lower = -1.5
ax.plot([node_x, node_x], [y_main, y_upper], color='k', linewidth=2)
ax.plot([node_x, node_x], [y_main, y_lower], color='k', linewidth=2)

cap_positions = [node_x + 0.8, node_x + 1.6]
cap_labels = ['C_{fb}', 'C_{f}']
right_bus = node_x + 3.2
for pos, label in zip(cap_positions, cap_labels):
    draw_line(node_x, y_upper, pos - 0.5, y_upper)
    draw_capacitor(pos, y_upper, label=label)
    draw_line(pos + 0.5, y_upper, right_bus, y_upper)

ax.text(node_x - 1.0, y_lower - 0.4, 'L_g + R_g + Z_{ac}', ha='center')
ax.plot([node_x, node_x - 1.0], [y_lower, y_lower], color='k', linewidth=2)
ax.plot([node_x - 1.0, node_x - 1.0], [y_lower, y_lower - 0.6], color='k', linewidth=2)
ax.plot([node_x, node_x], [y_lower, y_lower - 0.6], color='k', linewidth=2)

ax.plot([node_x - 1.0, node_x - 1.0], [y_lower, y_main], color='k', linewidth=2)
ax.plot([right_bus, right_bus], [y_upper, y_main], color='k', linewidth=2)

x_cursor = node_x + 0.5
for label in ['L_{f1}', 'L_{fb}', 'L_{lt}']:
    draw_inductor(x_cursor, x_cursor + 1, y_main, label=label)
    x_cursor += 1

ax.set_xlim(-0.5, x_cursor + 0.5)
ax.set_ylim(-2.5, 2.5)

os.makedirs('Figures', exist_ok=True)
fig.savefig('Figures/network_z_diagram.png', bbox_inches='tight', dpi=300)
print('Saved to Figures/network_z_diagram.png')

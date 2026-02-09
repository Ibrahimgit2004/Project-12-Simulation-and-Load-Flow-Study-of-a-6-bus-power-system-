import matplotlib.pyplot as plt
import numpy as np

# Data: Voltage Angles
bus_no = np.array([1, 2, 3, 4, 5, 6])
etap = np.array([0, -4.05, -7.79, -4.47, -7.48, -7.67])
newton = np.array([0, -4.07, -7.76, -4.48, -7.47, -7.64])

# --- Line Plot: Comparison between ETAP and Newton-Raphson ---
plt.figure(figsize=(10,6))
plt.plot(bus_no, etap, marker='o', linestyle='-', color='b', label="ETAP")
plt.plot(bus_no, newton, marker='s', linestyle='--', color='r', label="Newton-Raphson")

plt.title("Bus Voltage Angle Comparison: ETAP vs Newton-Raphson", fontsize=14)
plt.xlabel("Bus Number", fontsize=12)
plt.ylabel("Voltage Angle (Degree)", fontsize=12)
plt.xticks(bus_no)
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.show()


# --- Bar Chart of Voltage Angle Differences ---
difference = newton - etap

plt.figure(figsize=(10,6))
plt.bar(bus_no, difference, color="skyblue", edgecolor="black")
plt.axhline(0, color='gray', linewidth=1)

plt.title("Voltage Angle Difference (Newton-Raphson - ETAP)", fontsize=14)
plt.xlabel("Bus Number", fontsize=12)
plt.ylabel("Voltage Angle Difference (Degree)", fontsize=12)
plt.xticks(bus_no)
plt.grid(axis="y", linestyle="--", alpha=0.6)
plt.tight_layout()
plt.show()


# --- Table-style plot ---
fig, ax = plt.subplots(figsize=(7,3))
ax.axis('off')  # remove normal plot axis

# Table data
table_data = [
    ["Bus No", "ETAP (°)", "Newton-Raphson (°)"]
]
for i in range(len(bus_no)):
    table_data.append([bus_no[i], f"{etap[i]:.2f}", f"{newton[i]:.2f}"])

# Draw table
table = ax.table(cellText=table_data, cellLoc='center', loc='center')
table.auto_set_font_size(False)
table.set_fontsize(11)
table.scale(1.2, 1.2)

plt.title("Voltage Angle Comparison Table", fontsize=14, pad=10)
plt.show()


# --- Scatter plot with error bars ---
plt.figure(figsize=(10,6))
plt.errorbar(bus_no, etap, yerr=np.abs(difference), fmt='o', color='blue',
             ecolor='lightblue', elinewidth=2, capsize=5, label="ETAP (±Diff)")
plt.scatter(bus_no, newton, color='red', marker='x', s=100, label="Newton-Raphson")

plt.title("Scatter Plot with Error Bars (ETAP ± Difference)", fontsize=14)
plt.xlabel("Bus Number", fontsize=12)
plt.ylabel("Voltage Angle (Degree)", fontsize=12)
plt.xticks(bus_no)
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.show()

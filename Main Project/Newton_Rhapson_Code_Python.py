"""
Newton–Raphson PQ-only Power Flow.
Slack = bus 1; all other buses are PQ.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ------------------------------
# Bus Data (rows: [bus, Vm, Va(deg), P(MW), Q(MVAr), Pgen, Qgen])
bus_data = np.array([
    [1, 1.06, 0.0,   0,   0, 105,  0],
    [2, 1.00, 0.0, -20, -10,   0,  0],
    [3, 1.00, 0.0, -45, -15,   0,  0],
    [4, 1.00, 0.0, -40,  -5,   0,  0],
    [5, 1.00, 0.0, -60, -10,   0,  0],
    [6, 1.00, 0.0,   0,   0,  60,  0]
], dtype=float)

# ------------------------------
# Line Data: [from, to, r, x, b]
line_data = np.array([
    [1, 2, 0.010, 0.085, 0.020],
    [2, 5, 0.012, 0.100, 0.020],
    [1, 4, 0.015, 0.120, 0.025],
    [2, 4, 0.010, 0.085, 0.020],
    [4, 3, 0.020, 0.150, 0.030],
    [3, 6, 0.010, 0.070, 0.015],
    [5, 6, 0.012, 0.080, 0.015]
], dtype=float)

# Base voltages (kV)
V_base = np.array([230., 230., 230., 230., 230., 230.])

# ------------------------------
# 0) Pull basics
n_buses = bus_data.shape[0]
base_power = 100.0  # MVA
Vm = bus_data[:, 1].copy()
Va = np.deg2rad(bus_data[:, 2].copy())  # radians
Psp = bus_data[:, 3] / base_power      # specified real power (pu)
Qsp = bus_data[:, 4] / base_power      # specified reactive power (pu)

# ------------------------------
# 1) Build Y-bus (full shunt to both ends)
Y = np.zeros((n_buses, n_buses), dtype=complex)
for row in line_data:
    i = int(row[0]) - 1  # 0-based index
    j = int(row[1]) - 1
    r = row[2]
    x = row[3]
    b = row[4]
    Z = r + 1j * x
    Yij = 1.0 / Z
    Bsh = 1j * b  # full shunt added to both ends
    Y[i, i] += Yij + Bsh
    Y[j, j] += Yij + Bsh
    Y[i, j] -= Yij
    Y[j, i] = Y[i, j]

G = Y.real
B = Y.imag

# 2) Indices: slack = 0 (bus 1); PQ buses = others
slack = 0
pq = [i for i in range(n_buses) if i != slack]
npq = len(pq)

# 3) NR iteration settings
tol = 1e-6
maxIter = 30

it = 0
for it in range(1, maxIter + 1):
    V = Vm * np.exp(1j * Va)

    Pcalc = np.zeros(n_buses)
    Qcalc = np.zeros(n_buses)
    for i in range(n_buses):
        for k in range(n_buses):
            theta = Va[i] - Va[k]
            Pcalc[i] += Vm[i] * Vm[k] * (G[i, k] * np.cos(theta) + B[i, k] * np.sin(theta))
            Qcalc[i] += Vm[i] * Vm[k] * (G[i, k] * np.sin(theta) - B[i, k] * np.cos(theta))

    dP = Psp[pq] - Pcalc[pq]
    dQ = Qsp[pq] - Qcalc[pq]
    mismatch = np.concatenate([dP, dQ])

    if np.max(np.abs(mismatch)) < tol:
        break

    J1 = np.zeros((npq, npq))  
    J2 = np.zeros((npq, npq))  
    J3 = np.zeros((npq, npq))  
    J4 = np.zeros((npq, npq))  

    for a in range(npq):
        i = pq[a]
        J1[a, a] = -Qcalc[i] - B[i, i] * Vm[i] ** 2
        J3[a, a] = Pcalc[i] - G[i, i] * Vm[i] ** 2

        sum_dPdVi = 0.0
        sum_dQdVi = 0.0
        for k in range(n_buses):
            if k == i:
                continue
            theta = Va[i] - Va[k]
            sum_dPdVi += Vm[k] * (G[i, k] * np.cos(theta) + B[i, k] * np.sin(theta))
            sum_dQdVi += Vm[k] * (G[i, k] * np.sin(theta) - B[i, k] * np.cos(theta))

        J2[a, a] = 2 * G[i, i] * Vm[i] + sum_dPdVi
        J4[a, a] = -2 * B[i, i] * Vm[i] + sum_dQdVi

        for b in range(npq):
            k = pq[b]
            if k == i:
                continue
            theta = Va[i] - Va[k]
            J1[a, b] = Vm[i] * Vm[k] * (G[i, k] * np.sin(theta) - B[i, k] * np.cos(theta))
            J3[a, b] = -Vm[i] * Vm[k] * (G[i, k] * np.cos(theta) + B[i, k] * np.sin(theta))
            J2[a, b] = Vm[i] * (G[i, k] * np.cos(theta) + B[i, k] * np.sin(theta))
            J4[a, b] = Vm[i] * (G[i, k] * np.sin(theta) - B[i, k] * np.cos(theta))

    J = np.block([[J1, J2], [J3, J4]])
    dx = np.linalg.solve(J, mismatch)

    Va_updates = dx[0:npq]
    Vm_updates = dx[npq:npq + npq]
    for idx, bus_idx in enumerate(pq):
        Va[bus_idx] += Va_updates[idx]
        Vm[bus_idx] += Vm_updates[idx]

# ------------------- Results -------------------
V = Vm * np.exp(1j * Va)
voltage_magnitude = Vm
voltage_angle = np.rad2deg(Va)
V_real = voltage_magnitude * V_base

print(f"\nNewton–Raphson converged in {it} iterations\n")

print("Bus Voltages (p.u.) and Angles (degrees):")
voltages = []
for i in range(n_buses):
    print(f"Bus {i+1}: |V| = {voltage_magnitude[i]:.4f} p.u., Angle = {voltage_angle[i]:.2f}°")
    voltages.append([i+1, f"{voltage_magnitude[i]:.4f}", f"{voltage_angle[i]:.2f}"])

print("\nReal Voltages in kV:")
voltages_kv = []
for i in range(n_buses):
    print(f"Bus {i+1}: Voltage = {V_real[i]:.4f} kV, Angle = {voltage_angle[i]:.2f}°")
    voltages_kv.append([i+1, f"{V_real[i]:.4f}", f"{voltage_angle[i]:.2f}"])

print("\nReal and Reactive power of the Buses:")
powers = []
for i in range(n_buses):
    S_bus = V[i] * np.conjugate(np.dot(Y[i, :], V))
    P_bus = np.real(S_bus) * base_power
    Q_bus = np.imag(S_bus) * base_power
    print(f"Bus {i+1}: Real Power = {P_bus:.2f} MW, Reactive Power = {Q_bus:.2f} MVAR")
    powers.append([i+1, f"{P_bus:.2f}", f"{Q_bus:.2f}"])

# ------------------- Combine into Table -------------------
df1 = pd.DataFrame(voltages, columns=["Bus", "|V| (p.u.)", "Angle (°)"])
df2 = pd.DataFrame(voltages_kv, columns=["Bus", "Voltage (kV)", "Angle (°)"])
df3 = pd.DataFrame(powers, columns=["Bus", "P (MW)", "Q (MVAR)"])

df_final = df1.merge(df2, on="Bus").merge(df3, on="Bus")

# Show final combined table
print("\nFinal Results Table:\n")
print(df_final.to_string(index=False))

# ---------------- Save as Image ----------------
fig, ax = plt.subplots(figsize=(9, 3))
ax.axis("off")
tbl = ax.table(cellText=df_final.values, colLabels=df_final.columns, cellLoc="center", loc="center")

tbl.auto_set_font_size(False)
tbl.set_fontsize(10)
tbl.scale(1.2, 1.2)

# Bold headers
for (row, col), cell in tbl.get_celld().items():
    if row == 0:
        cell.set_text_props(weight="bold", color="black")
        cell.set_facecolor("#e0e0e0")

plt.savefig("NR_results.png", dpi=300, bbox_inches="tight")
plt.show()

print("\n✅ Table saved as 'NR_results.png'")

import numpy as np
import matplotlib.pyplot as plt
from te_integrate_plot import compute_power_flux_kp

# 固定 wavelength = 0.4 um (400 nm)
wavelength = 0.4  # um
k0 = 2 * np.pi / wavelength

# d1 掃描範圍 (單位: um)
d1_values = np.linspace(0.0, 0.8, 400)  # 0~800 nm
P_ka_values = []

# 其他參數
n_list = [1.0, 2.52, 2.58, 2.52, 2.58, 2.52, 2.58, 2.52, 2.58, 2.52, 2.58, 2.52, 2.58, 2.52, 2.58, 2.52, 0.05-20j]
layer_src = 8
layer_obs = 0
z_src = 0.0015   # 250 nm from interface (far field)
z_obs = -3.0     # 1500 nm behind source (away from interface)

print('三層結構: Air | Glass (d1) | Air')
print('掃描 d1 (厚度)...')
for d1 in d1_values:
    d_list = [0.0, 0.0195 + d1, 0.003, 0.01, 0.003, 0.01, 0.003, 0.01, 0.003, 0.01, 0.003, 0.01, 0.003, 0.01, 0.003, 0.1595]
    ka = k0 * n_list[layer_obs]
    P = compute_power_flux_kp(n_list, d_list, layer_src, z_src, layer_obs, z_obs, ka)
    P_ka_values.append(abs(P/ka)*3/2)
    print(f'  d1 = {d1*1000:.1f} nm, |P/ka| = {abs(P/ka):.4f}')

# 繪圖
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(d1_values * 1000+250, P_ka_values, 'b-', linewidth=1.5, label='Air|Glass(d1)|Air')
ax.set_xlabel('Glass thickness d1 (nm)', fontsize=12)
ax.set_ylabel('EE', fontsize=12)
ax.set_title(f'Fabry-Perot: Power flux vs Glass thickness\nAir|Glass(d1)|Air, wavelength={wavelength*1000:.0f}nm', fontsize=12)
ax.legend(fontsize=10)
ax.grid(True, alpha=0.3)
ax.set_xlim([250, 1050])
ax.set_ylim([0, 1.0])

plt.tight_layout()
plt.savefig('power_vs_d1.png', dpi=150)
plt.show()

print(f'\nPlot saved as power_vs_d1.png')

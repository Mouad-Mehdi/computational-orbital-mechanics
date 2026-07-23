import matplotlib.pyplot as plt
import numpy as np
import utils.utilities as ut

# Physical parameters:
mass_sun = 1.98847e30
mass_planet = 5.9722e24
G = 6.67430e-11

# RK4 parameters:
dt = 3600
years = 100

# State vector is of form [x, y, vx, vy]
initial_state = [
    1.495978707e11,  # x (m)
    0.0,          # y (m)
    0.0,         # vx (m/s)
    29780.0,     # vy (m/s)
]

# Right-hand side of the orbit ODE:
def f(t, state):
    x, y, vx, vy = state
    r = np.sqrt(x**2 + y**2)
    return np.array([vx, vy, -(G * mass_sun / r**3 ) * x, -(G * mass_sun / r**3 ) * y])

# Numerical solution:
time, states = ut.rk4(f, 0, years * 365.25 * 24 * 3600 , dt, initial_state)

x = states[:,0]
y = states[:,1]
vx = states[:,2]
vy = states[:,3]
momentum_data = x * vy - y * vx

time_years = time / (86400 * 365.25)

fig, ax = plt.subplots(1, 2, figsize=(6,4))

orbit = ax[0]
orbit.grid(True)
orbit.scatter(0, 0, color = "Red", s = 20, label="Sun")
orbit.axis("Equal")
orbit.plot(x, y, alpha = 0.8)
orbit.set_title(f"Earth's orbit around the Sun over {years} years (RK4)", size=7)
orbit.legend(loc= "upper right")

momentum = ax[1]
momentum.grid(True)
momentum.set_xlabel("Time (Years)")
momentum.set_ylabel("Specific Angular Momentum (m^2/s)")
momentum.plot(time_years, momentum_data, color="Blue", label = "specific angular momentum")
momentum.set_title("Specific angular momentum conservation error under RK4", size=6)

plt.tight_layout()

plt.savefig("images/angular_momentum.png", dpi= 400)

import matplotlib.pyplot as plt
import numpy as np
import utils.utilities as ut
from matplotlib.animation import FuncAnimation

# Physical parameters:
mass_sun = 1.98847e30
mass_planet = 5.9722e24
G = 6.67430e-11

# RK4 parameters:
dt = 3600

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


time, states = ut.rk4(f, 0, 365.25 * 24 * 3600 , dt, initial_state)

x = states[:,2]
y = states[:,3]

plt.grid(True)
plt.plot(x,y, label = "Earth's orbit around the sun")
plt.scatter(0,0, color = "Red",label = "Sun")
plt.axis("Equal")
plt.legend(loc="upper right")
plt.show()

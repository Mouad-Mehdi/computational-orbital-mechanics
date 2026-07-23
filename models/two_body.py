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

# Analytical solution parameters:
x0, y0, vx0, vy0 = initial_state
r0 = np.sqrt(x0**2 + y0**2)
specific_momentum = x0 * vy0 - y0 * vx0
ex = ((specific_momentum * vy0) / (G * mass_sun)) - x0 / r0
ey = (-(specific_momentum * vx0) / (G * mass_sun)) - y0 / r0
eccentricity = np.sqrt(ex**2 + ey**2)
periapsis_angle = np.atan2(ey, ex)

# Analytical function:
def r_analytical(theta):
    return (specific_momentum**2 /(G * mass_sun)) / (1 + eccentricity *  np.cos(theta - periapsis_angle))


# Right-hand side of the orbit ODE:
def f(t, state):
    x, y, vx, vy = state
    r = np.sqrt(x**2 + y**2)
    return np.array([vx, vy, -(G * mass_sun / r**3 ) * x, -(G * mass_sun / r**3 ) * y])

#Analytical solution:
theta = np.linspace(0, 2*np.pi, 1000)
x_analytical = r_analytical(theta) * np.cos(theta)
y_analytical = r_analytical(theta) * np.sin(theta)

# Numerical solution:
time, states = ut.rk4(f, 0, 365.25 * 24 * 3600 , dt, initial_state)

x = states[:,0]
y = states[:,1]

plt.grid(True)
plt.plot(x, y, color="Blue", label = "Earth's orbit around the sun (RK4)")
plt.plot(x_analytical, y_analytical, color="Orange", label = "Earth's orbit around the sun (Analytical solution)")
plt.scatter(0,0, color = "Red",label = "Sun")
plt.axis("Equal")
plt.legend(loc="upper right")
plt.show()

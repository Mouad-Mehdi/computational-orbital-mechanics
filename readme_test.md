# computational-orbital-mechanics

This project explores computational orbital mechanics through the mathematical and numerical study of gravitational dynamical systems. It starts with the classical two-body problem, deriving its analytical solution from Newtonian mechanics and Binet's equation, before moving toward numerical integration and more general formulations.

The project then introduces the Hamiltonian formulation of the two and three-body problems, providing the mathematical framework needed to study the geometry underlying Hamiltonian dynamics. In particular, it explores symplectic geometry and why Hamiltonian flows preserve the symplectic form.

Finally, these ideas are applied to symplectic numerical integration, including the derivation and implementation of the Symplectic Euler method. The goal is not simply to simulate orbits, but to understand the mathematical structure behind the dynamics and how different numerical methods interact with that structure.

## Why should I care?

Numerical simulations of dynamical systems are not just about obtaining a trajectory that looks correct. Over long time scales, numerical errors can accumulate and produce qualitatively incorrect behavior.

Hamiltonian systems have a rich geometric structure that ordinary numerical methods do not necessarily preserve. Symplectic integrators are designed to respect this structure, making them particularly well suited for long term simulations of Hamiltonian systems such as planetary orbits.

This project explores why that structure matters, how it arises from Hamiltonian mechanics, and how it can be exploited when designing numerical methods.

## Features
- Derived Binet's equation from first principles and obtained its analytical solution.
- Implemented RK4 to numerically solve the two-body problem.
- Developed the Hamiltonian formulation of the two and three-body problems.
- Provided a detailed explanation of symplectic spaces and the preservation of the symplectic form under Hamiltonian flows.

## Repository Structure

```text
.
├── images/                     # Figures used in the report/README
├── models/
│   ├── angular_momentum_rk4.py # Checking angular momentum conservation
│   └── kepler.py             # RK4 implementation of the kepler problem
├── utils/
│   └── utilities.py            # Numerical solvers and helper functions
└── README.md                   # Project documentation
```

## Table of Contents
- [1. The Kepler problem](#1-the-kepler-problem)
    - [1.1 The orbit equation](#11-the-orbit-equation)
    - [1.2 RK4 Implementation](#12-rk4-implementation)
    - [1.3 Results](#13-results)
- [2. General Two-Body problem](#2-general-two-body-problem)
    - [2.1 Derivation](#21-derivation)
    - [2.2 RK4 Implementation](#22-implementation)
    - [2.3 Results](#23-results)
- [3. Symplectic Integrators](#3-symplectic-integrators)
    - [3.1 Lagrangian Mechanics](#31-lagrangian-mechanics)
    - [3.2 Hamiltonian Mechanics](#32-hamiltonian-mechanics)
    - [3.3 Two Body Problem Hamiltonian reformulation](#33-two-body-reformulation)
    - [3.4 Symplectic Geometry](#34-symplectic-geometry)
    - [3.5 Hamiltonian Flow](#35-hamiltonian-flow)
    - [3.6 Symplectic Euler](#36-symplectic-euler)

## 1. The Kepler problem

### 1.1 Orbit equation

The Kepler problem consits of considering two objects orbiting each other, in this exemple, we consider a planet orbiting its Star.

if we consider the star as a stationnary object, the force exerted on the planet is given by:

$$
\mathbf{F} = - G \frac{m_1 M}{r^3} \mathbf{r} = m_1 \mathbf{a}
$$

i.e.;

$$
\ddot{\mathbf{r}} = - G \frac{m_1 M}{r^3} \mathbf{r}
$$

this yields the component equations:

$$
\begin{cases}
\ddot{x} = -G \frac{M}{r^3} x \\
\ddot{y} = -G \frac{M}{r^3} y
\end{cases}
$$

Or, in canonical form:

$$
\dot{U} = 
\begin{pmatrix}
 \dot{x} \\
 \dot{y} \\
 -G \frac{M}{r^3} x \\
 -G \frac{M}{r^3} y
\end{pmatrix} = 
f(U)
$$

With our state vector being:

$$
U = 
\begin{pmatrix}
x \\
y \\
\dot{x} \\
\dot{y}
\end{pmatrix}
$$

Since $f \in C^{\infty}(\mathbb{R}^{4}-{0_E})$, the associated Cauchy problem admits a unique maximum solution. The problem is thus well defined.

### 1.2 RK4 implementation

We will proceed by numerically solving the differential equation using Fourth order Runge-Kutta, which is a numerical method defined as follow :

$$
U_{n+1} = U_n + \frac{dt}{6}(k_1 + 2k_2 +2k_3 +k_4) \\
$$

A full explanation and derivation of this method can be found in the [Fourth-order Runge-Kutta](https://github.com/Mouad-Mehdi/computational-ballistics/blob/main/README.md#32-fourth-order-runge-kutta-rk4) section of my projectile motion project.

My implementation directly mirrors the mathematical definition :

```python
def rk4(f, dt, end, initial_state):
    N = int(end/dt)

    state = np.array(initial_state, dtype=np.float64)
    points = []
    times = np.zeros(N+1)

    points.append(state)

    for i in range(N):
        t = i * dt

        k1 = f(t, state)
        k2 = f(t + dt/2, state + (dt/2) * k1)
        k3 = f(t + dt/2, state + (dt/2) * k2)
        k4 = f(t + dt, state + dt*k3)

        state = state + (dt/6)*(k1 +2*k2 + 2*k3 + k4)
        
        points.append(state)
        times[i+1] = (i+1) * dt
    return times, np.array(points, dtype = np.float64)
```

Considering realistic initial positions and velocities for Earth, the following code uses my implementation of RK4 and the first order formulation of the problem to solve and plot the position over time :

```python
#Physical constants
mass_sun = 1.98847e30
mass_planet = 5.9722e24
G = 6.67430e-11

#Simulation parameters
dt = 3600 
years = 1
end = 365.25 * 24 * 3600 * years

initial_state = [
    1.495978707e11,  # x (m)
    0.0,          # y (m)
    0.0,         # vx (m/s)
    29780.0,     # vy (m/s)
]

#Right Hand side of the orbital ODE
def f(t, state) :
    state = np.array(state, dtype = np.float64).copy()
    x, y, vx, vy = state
    r = np.hypot(x ,y)

    ax = - (G* mass_sun / r**3) * x
    ay = - (G* mass_sun / r**3) * y
    
    return np.array([vx, vy, ax, ay])

times, points = rk4(f, dt, end, initial_state)

X = points[:,0]
Y = points[:,1]

plt.title(f"Earth's orbit around the Sun over {years} years (dt = {dt})")
plt.plot(X, Y, label="Earth", color = 'royalblue', linewidth=2)
plt.scatter(0, 0, color='orange', label = 'sun', s=100, zorder=3)
plt.grid(True, color='#dddddd', linewidth=0.8)
plt.axis('equal')
plt.legend(loc="upper right")
```

### 1.3 Results

We can see that the orbit is remarquably stable with a relatively big time step (a day) over the course of 100 years

![Earth](images/earth_rk4.png)

## 2. General Two-Body problem

### 2.1 Orbit equation

Our first derivation assumed that the mass of the second object was negligible compared to that of the first one, while this is true for a planet orbiting its star, It is not a reasonable assumption for many binary systems. The following derivation accounts for this: 

Instead of solving the equation for the motion of one of the two bodies, we will be solving the equation of motion for their relative center of mass.

The center of mass of the two objects is:

$$
\mathbf{R} = \frac{m_1 \mathbf{r_1} + m_2 \mathbf{r_2} }{m_1 + m_2}
$$

differentiating twice with respect to time yields:

$$
\ddot{\mathbf{R}} = \frac{m_1 \ddot{\mathbf{r}}_1 + m_2 \ddot{\mathbf{r_2}}}{m_1 + m_2}
$$

i.e.,

$$
\mathbf{\ddot{R}} = \vec{0}
$$

The center of mass of the system thus moves in a straight line at constant speed.

Define the relative position :

$$
\mathbf{r} = \mathbf{r_1} - \mathbf{r_2}
$$

Differentiating twice yields the equation of relative motion:

$$
\mathbf{\ddot{r}} = \mathbf{\ddot{r}_2} - \mathbf{\ddot{r}_1}
$$

i.e.,

$$
\mathbf{\ddot{r}} = -\frac{G m_1}{r^3} \mathbf{r} - \frac{G m_2}{r^3} \mathbf{r}
$$

i.e.,

$$
\mathbf{\ddot{r}} = - \frac{G(m_1 + m_2)}{r^3} \mathbf{r}
$$

setting $M = m_1 + m_2$ yields:

$$
\mathbf{\ddot{r}} = - \frac{G M}{r^3} \mathbf{r}
$$

Notice that this is exactly the same equation as the fixed two-body problem.

Retrieving the two trajectories can be done with the following equation :

$$
\begin{cases}
\mathbf{r_1} = \mathbf{R} -\frac{m_2}{m_1 + m_2} \mathbf{r} \\
\mathbf{r_2} = \mathbf{R} +\frac{m_1}{m_1 + m_2} \mathbf{r}
\end{cases}
$$

Since the center of mass moves at constant speed, we will be working in the referential were $\mathbf{R} = 0$

the problem will once again be formulated as a first order system :

$$
\dot{U} = 
\begin{pmatrix}
 \dot{x}_1 \\
 \dot{y}_1 \\
G \frac{M}{r^3} x_1 \\
G \frac{M}{r^3} y_1 \\
 \dot{x}_2 \\
 \dot{y}_2 \\
 -G \frac{M}{r^3} x_2 \\
 -G \frac{M}{r^3} y_2
\end{pmatrix} = 
f(U)
$$

With :

$$
U = 
\begin{pmatrix}
x_1 \\
y_1 \\
\dot{x_1} \\
\dot{y_1} \\
x_2 \\
y_2 \\
\dot{x_2} \\
\dot{y_2}
\end{pmatrix}
$$

This time, $f$ defined on every point of $\mathbb{R}^8$ were $(x_1 - x_2) ^2 + (y_1 - y_2)^2 \neq 0$, i.e.; when the two masses don't occupy the same position. 

Setting $E$ as the points of $\mathbb{R}^8$ where $f$ is defined, $f \in C^{\infty}(E)$. We are thus garanteed the existance of a unique maximum solution to the associated Cauchy problem. The problem is well defined.

### 2.2 Implementation

```python

# Physical parameters:
mass_1 = 1.989e30
mass_2 = 1.989e30
G = 6.67430e-11

# RK4 parameters:
dt = 3600
end = 10 * (2 * np.pi * np.sqrt((1.496e11)**3 / (G * (mass_1 + mass_2))))

# State vector is of form [x, y, vx, vy]
initial_state = [
    0.748e11,  # x (m)
    0.0,          # y (m)
    0.0,         # vx (m/s)
    -15000,     # vy (m/s)
    -0.748e11,  # x (m)
    0.0,          # y (m)
    0.0,         # vx (m/s)
    15000,     # vy (m/s)
]

def f(t, state):
    state = np.array(state, dtype=np.float64).copy()

    x1, y1, vx1, vy1, x2, y2, vx2, vy2 = state

    r = np.hypot(x1 - x2, y1 - y2)

    ax1 = -G * mass_1 * (x1 - x2) / r**3
    ay1 = -G * mass_1 * (y1 - y2) / r**3

    ax2 = -G * mass_2 * (x2 - x1) / r**3
    ay2 = -G * mass_2 * (y2 - y1) / r**3

    return np.array([
        vx1, vy1, ax1, ay1,
        vx2, vy2, ax2, ay2
    ], dtype=np.float64)

times, points = rk4(f, dt, end, initial_state)

X1 = points[:,0]
Y1 = points[:,1]

X2 = points[:,4]
Y2 = points[:,5]

plt.title(f"Two bodies orbiting each other, RK4 (dt = {dt}s)")
plt.plot(X1, Y1, label="Body 1", color = 'royalblue', linewidth=1.5)
plt.plot(X2, Y2, label="Body 2", color = 'red', linewidth=1.5)
plt.scatter(0, 0, color='orange', label = 'Center of mass', s=100, zorder=3)
plt.grid(True, color='#dddddd', linewidth=0.8)
plt.axis('equal')
plt.legend(loc="upper right")
```

### 2.3 Results

![Earth](images/full_two_body_2.png)
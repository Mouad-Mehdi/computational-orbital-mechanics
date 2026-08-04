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

### 1.1 The orbit equation

We consider a planet of mass $m_1$ orbiting around a star of mass $M$.

According to Newton's law of universal gravitation, the force exerted on the planet by the star is:

$$
\mathbf{F} = -G \frac{m_1 M}{r^2} \hat{\mathbf{r}}
$$

Where $\mathbf{r}$ is the position of the planet and $\hat{\mathbf{r}} = \frac{\mathbf{r}}{r}$

Newton's second law tells us that:

$$
\Sigma{\mathbf{F}_{ext}} = m_1 \mathbf{a}
$$

Combining these two and assuming gravity is the only force at play gives us:

$$
\mathbf{F} = - G \frac{m_1 M}{r^2} \hat{\mathbf{r}} = m_1 \mathbf{a}
$$

i.e.,

$$
\mathbf{\ddot{r}} = -G \frac{M}{r^3} \mathbf{r}
$$

This yields the component equations:

$$
\begin{cases}
\ddot{x} = -G \frac{M}{r^3} x \\
\ddot{y} = -G \frac{M}{r^3} y
\end{cases}
$$

Since the planet orbits around a single point, it is more convenient to represent it in polar coordinates:

$$
\begin{cases}
x = r \cos (\theta) \\
y = r \sin (\theta)
\end{cases}
$$

The associated unit vectors are:

$$
\begin{cases}
\hat {\mathbf{r}} = (\cos (\theta), \sin(\theta)) \\
\hat {\mathbf{\theta}} = (-\sin (\theta), \cos(\theta))
\end{cases}
$$

The velocity equations are thus:

$$
\begin{cases}
\dot{x} = \dot{r} \cos (\theta) - r \dot{\theta} \sin(\theta) \\
\dot{y} = \dot{r} \sin (\theta) + r \dot{\theta} \cos(\theta)
\end{cases}
$$

Differentiating with respect to time once more yields:

$$
\begin{cases}
\ddot{x} = \ddot{r} \cos (\theta) - \dot{r} \dot{\theta} \sin (\theta) - (\dot{r} \dot{\theta} + r \ddot{\theta} ) \sin(\theta) - r \dot{\theta}^2 \cos(\theta)  \\
\ddot{y} = \ddot{r} \sin(\theta) + \dot{r} \dot{\theta} \cos(\theta) + (\dot{r} \dot{\theta} + r \ddot{\theta} ) \cos(\theta) - r \dot{\theta}^2 \sin{\theta}
\end{cases}
$$

i.e.,

$$
\begin{cases}
\ddot{x} = (\ddot{r} - r\dot{\theta}^2 ) \cos (\theta) - (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \sin(\theta) \\
\ddot{y} = (\ddot{r} - r\dot{\theta}^2 ) \sin (\theta) + (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \cos(\theta) \\
\end{cases}
$$

Substituting into the acceleration equations:

$$
\begin{cases}
\ddot{x} = -G \frac{M}{r^2} \cos(\theta) \\
\ddot{y} = -G \frac{M}{r^2} \sin(\theta)
\end{cases}
$$

i.e.,

$$
\begin{cases}
(\ddot{r} - r\dot{\theta}^2 ) \cos (\theta) - (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \sin(\theta) = -G \frac{M}{r^2} \cos(\theta)\\
(\ddot{r} - r\dot{\theta}^2 ) \sin (\theta) + (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \cos(\theta) = -G \frac{M}{r^2} \sin(\theta) \\
\end{cases}
$$

And:

$$
\begin{cases}
\ddot{x} = (\ddot{r} - r\dot{\theta}^2 ) \hat{\mathbf{r}}_x + (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \hat{\mathbf{\theta}}_x \\
\ddot{y} = (\ddot{r} - r\dot{\theta}^2 ) \hat{\mathbf{r}}_y + (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \hat{\mathbf{\theta}}_y
\end{cases}
$$

i.e.,

$$
\mathbf{a} = (\ddot{r} - r\dot{\theta}^2 ) \hat{\mathbf{r}} + (2 \dot{r} \dot{\theta} + r\ddot{\theta} ) \hat{\mathbf{\theta}}
$$

The updated differential equations thus become:

$$
\begin{cases}
(\ddot{r} - r\dot{\theta}^2 ) = -G \frac{M}{r^2}\\
(2 \dot{r} \dot{\theta} + r\ddot{\theta} ) = 0
\end{cases}
$$

Multiplying the second equation by r yields:

$$
(2 r \dot{r} \dot{\theta} + r^2\ddot{\theta} ) = 0
$$

i.e.,

$$
\frac{d}{dt}(r^2 \dot{\theta}) = 0
$$

Therefore:

$$
r^2 \dot{\theta} = h \ , h \in \mathbb{R}
$$

Thus proving the conservation of specific angular momentum.

Solving for $\dot{\theta}$ gives:

$$
\dot{\theta} = \frac{h}{r^2}
$$

Let $u = \frac{1}{r}$:

$$
\dot{\theta} = h u^2
$$

We know that:

$$
r = \frac{1}{u(\theta(t))}
$$

i.e.,

$$
\frac{dr}{dt} = \frac{d}{dt}(\frac{1}{u(\theta(t))})
$$

i.e.,

$$
\frac{dr}{dt} = \frac{d \theta}{dt} \frac{d}{d\theta}(\frac{1}{u}) 
$$

i.e.,

$$
\dot{r} = \frac{-u'}{u^2} \dot{\theta} = -h u' \text{ ,with } u' = \frac{du}{d\theta}
$$

Differentiating with respect to time once again yields:

$$
\ddot{r} = -h \frac{du'}{dt} = -h \dot{\theta} u''
$$

i.e.,

$$
\ddot{r} = -h^2 u^2 u''
$$

Substituting into the radial equation gives:

$$
-h^2 u^2 u'' - h^2 u^3 = - G M u^2
$$

Dividing by $-h^2 u^2$ yields:

$$
u'' + u = \frac{GM}{h^2}
$$

Which is Binet's equation. Solving it requires solving the homogeneous equation:

$$
u'' + u = 0
$$

Which requires solving the characteristic equation:

$$
\lambda^2 + 1 = 0
$$

i.e.,

$$
\lambda = \pm i \in \mathbb{C}
$$

Therefore:

$$
u_h = C_1 \cos(\theta) + C_2 \sin(\theta)
$$

Since the right-hand side of Binet's equation is constant, the function 

$$
u_p : \theta \mapsto \frac{GM}{h^2}
$$

is a particular solution of the equation.

The full solution is therefore:

$$
u : \theta \mapsto \frac{GM}{h^2} + C_1 \cos(\theta) + C_2 \sin(\theta)
$$

Since: 

$$
A \cos(\theta - \theta _p) = A \cos(\theta) \cos(\theta _p) + A \sin(\theta) \sin(\theta _p)
$$

We can define:

$$
A \cos(\theta - \theta _p) = C_1 \cos(\theta) + C_2 \sin(\theta)
$$

Where:

$$
\begin{cases}
C_1 = A \cos(\theta _p) \\
C_2 = A \sin(\theta _p)
\end{cases}
$$

i.e.,

$$
C_1^2 + C_2^2 = A^2(\cos^2(\theta _p) + \sin^2(\theta _p))
$$

i.e.,

$$
A = \sqrt{C_1^2 + C_2^2}
$$

The equation thus becomes:

$$
u : \theta \mapsto \frac{GM}{h^2} + A \cos(\theta - \theta _p)
$$

i.e.,

$$
u(\theta) = \frac{GM}{h^2}( 1 + \frac{Ah^2}{GM} \cos(\theta - \theta _p) )
$$

Defining the eccentricity by:

$$
e = \frac{A h^2}{GM}
$$

And substituting into the solution:

$$
u(\theta) = \frac{GM}{h^2}( 1 + e \cos(\theta - \theta _p) )
$$

Which finally yields the orbital trajectory:

$$
r(\theta) = \frac{1}{u(\theta)} = \frac{h^2/GM}{1 + e \cos(\theta - \theta _p)}
$$

Lastly, we need to compute the initial conditions $h$, $\theta _ 0$ and $e$:

$$
h = r^2 \dot{\theta}
$$

Since it's a constant we can compute it using the initial conditions:

$$
h = r_0^2 \dot{\theta _ 0}
$$

i.e.,

$$
h = x_0 \dot{y}_0 - y_0 \dot{x}_0
$$

The remaining two can be obtained from the eccentricity vector:

$$
\mathbf{e} = \frac{\mathbf{v} \times \mathbf{h}}{GM} - \hat{\mathbf{r}}
$$

Where:

$$
\begin{cases}
e = \lVert \mathbf{e} \rVert = \sqrt{e_x^2 + e_y^2} \\
\theta _p = \text{atan2}(e_y,e_x)
\end{cases}
$$

We know that:

$$
\mathbf{h} = \mathbf{r} \times \mathbf{v}
$$

i.e.,

$$
\mathbf{h} = 
\begin{pmatrix}
x \\
y \\
0
\end{pmatrix}
\times
\begin{pmatrix}
\dot{x} \\
\dot{y} \\
0
\end{pmatrix} =
\begin{pmatrix}
0 \\
0 \\
x \dot{y} - y \dot{x}
\end{pmatrix}
$$

i.e.,

$$
\mathbf{h} =
\begin{pmatrix}
0 \\
0 \\
h
\end{pmatrix}
$$

From this we can compute the final cross product need for the eccentricity vector:

$$
\mathbf{v} \times \mathbf{h} = 
\begin{pmatrix}
h \dot{y} \\
 -h \dot{x} \\
0
\end{pmatrix}
$$

$\Rightarrow$

$$
\mathbf{e} = 
\begin{pmatrix}
\frac{h \dot{y}}{GM} - \frac{x_0}{r_0} \\
 -\frac{h \dot{x}}{GM} - \frac{y_0}{r_0} \\
0
\end{pmatrix}
$$

i.e.,

$$
\begin{cases}
e_x = \frac{h \dot{y}}{GM} - \frac{x_0}{r_0} \\
e_y = -\frac{h \dot{x}}{GM} - \frac{y_0}{r_0}
\end{cases}
$$

This analytical solution provides an exact expression of the orbit and will serve as a first benchmark to test our numerical methods.

### 1.2 RK4 Implementation

A derivation and explanation of RK4 can be found in the [Fourth-order Runge-Kutta](https://github.com/Mouad-Mehdi/computational-ballistics/blob/main/README.md#32-fourth-order-runge-kutta-rk4) section of my projectile motion project.

To use the RK4 approximation, we must first write the problem using a state vector:

$$
s =
\begin{pmatrix}
x \\
y \\
\dot{x} \\
\dot{y}
\end{pmatrix}
$$

Given the following differential equations:

$$
\begin{cases}
\dot{x} = \dot{x} \\
\dot{y} = \dot{y} \\
\ddot{x} = -G \frac{M}{r^3} x \\
\ddot{y} = -G \frac{M}{r^3} y
\end{cases}
$$

We can write the system as:

$$
\dot{s} = 
\begin{pmatrix}
\dot{x} \\
\dot{y} \\
 -G \frac{M}{r^3} x \\
 -G \frac{M}{r^3} y
\end{pmatrix}
$$

i.e.,

$$
\dot{s} = f(s)
$$

With:

$$
f : 
\begin{pmatrix}
x \\
y \\
\dot{x} \\
\dot{y}
\end{pmatrix} \mapsto
\begin{pmatrix}
\dot{x} \\
\dot{y} \\
 -G \frac{M}{r^3} x \\
 -G \frac{M}{r^3} y
\end{pmatrix}
$$

This exactly mirrors the implementation I choose to use:

```Python
# State vector is of form [x, y, vx, vy]
initial_state = [
    1.495978707e11,  # x (m)
    0.0,          # y (m)
    0.0,         # vx (m/s)
    29780.0,     # vy (m/s)
]

def f(t, state):
    x, y, vx, vy = state
    r = np.sqrt(x**2 + y**2)
    return np.array([vx, vy, -(G * mass_sun / r**3 ) * x, -(G * mass_sun / r**3 ) * y])

time, states = ut.rk4(f, 0, 365.25 * 24 * 3600 , h, initial_state)
```

Since the analytical solution is calculated in polar form $(r,\theta)$ and the numerical one is approximated in the cartesian plane $(x,y)$, we will be comparing them by converting the analytical solution into the cartesian plane:

$$
\begin{cases}
x = r \cos{\theta} \\
y = r \sin{\theta}
\end{cases}
$$

```Python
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

#Analytical solution:
theta = np.linspace(0, 2*np.pi, 1000)
x_analytical = r_analytical(theta) * np.cos(theta)
y_analytical = r_analytical(theta) * np.sin(theta)
```
### 1.3 Results

The following plot displays the orbit of the Earth around the Sun as calculated by RK4 and the slight variation of the specific angular momentum caused by the accumulation of numerical errors:

![Earth's orbit](images/angular_momentum.png)

## 2. General Two-Body problem

### 2.1 Derivation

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
(m_1 + m_2) \mathbf{\ddot{R}} = \vec{0}
$$

i.e.,

$$
\mathbf{\ddot{R}} = \vec{0}
$$

The center of mass of the system thus moves in a straight line at constant speed.

Define the relative position:

$$
\mathbf{r} = \mathbf{r_2} - \mathbf{r_1}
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

Notice that this is exactly the same equation as the fixed two-body problem, it thus has the exact same solution:

$$
r(\theta) = \frac{h^2/GM}{1 + e \cos(\theta - \theta _p)}
$$

Finding the individual orbit equations require us solving the following system:

$$
\begin{cases}
\ddot{\mathbf{R}} = \frac{m_1 \ddot{\mathbf{r}}_1 + m_2 \ddot{\mathbf{r_2}}}{M} \\
\mathbf{\ddot{r}} = \mathbf{\ddot{r}_2} - \mathbf{\ddot{r}_1}
\end{cases}
$$

i.e.,

$$
\begin{cases}
m_1 \ddot{\mathbf{r}}_1 + m_2 \ddot{\mathbf{r_2}} = M \mathbf{\ddot{R}} \\
\mathbf{\ddot{r}} = \mathbf{\ddot{r}_2} - \mathbf{\ddot{r}_1}
\end{cases}
$$

This gives:

$$
\begin{cases}
\mathbf{r_1} = \mathbf{R} -\frac{m_2}{m_1 + m_2} \mathbf{r} \\
\mathbf{r_2} = \mathbf{R} +\frac{m_1}{m_1 + m_2} \mathbf{r}
\end{cases}
$$

since $\mathbf{\ddot{R}} = 0$, we can use the center of mass reference frame where $\mathbf{R} = 0$:

$$
\begin{cases}
\mathbf{r_1} = -\frac{m_2}{m_1 + m_2} \mathbf{r} \\
\mathbf{r_2} = \frac{m_1}{m_1 + m_2} \mathbf{r}
\end{cases}
$$

### 2.2 Implementation

Since we need to calculate the position of the two bodies at once, our state vector needs to include the positions and velocities of the two objects:

$$
\mathbf{s} =
\begin{pmatrix}
x_1 \\
y_1 \\
\dot{x}_1 \\
\dot{y}_1 \\
x_2 \\
y_2 \\
\dot{x}_2 \\
\dot{y}_2
\end{pmatrix}
$$

Consequently, the equation satisfied by the state vector will also change:

$$
\mathbf{\dot{s}} = 
\begin{pmatrix}
\dot{x}_1 \\
\dot{y}_1 \\
\ddot{x}_1 \\
\ddot{y}_1 \\
\dot{x}_2 \\
\dot{y}_2 \\
\ddot{x}_2 \\
\ddot{y}_2
\end{pmatrix} =
\begin{pmatrix}
\dot{x}_1 \\
\dot{y}_1 \\
\frac{GM}{r^3} x_1 \\
\frac{GM}{r^3} y_1 \\
\dot{x}_2 \\
\dot{y}_2 \\
 -\frac{GM}{r^3} x_2\\
 -\frac{GM}{r^3} y_2
\end{pmatrix}
$$

i.e.,

$$
\mathbf{\dot{s}} = f(\mathbf{s})
$$

Where $f$ is:

$$
f : \mathbf{s} \mapsto 
\begin{pmatrix}
\dot{x}_1 \\
\dot{y}_1 \\
\frac{GM}{r^3} x_1 \\
\frac{GM}{r^3} y_1 \\
\dot{x}_2 \\
\dot{y}_2 \\
 -\frac{GM}{r^3} x_2\\
 -\frac{GM}{r^3} y_2
\end{pmatrix}
$$

### 2.3 Results:

As expected, the Two bodies both orbit their common center of mass:

![Full Two-Body](images/full_two_body.png)

Despite RK4 being a fourth-order method, we can already notice the orbits drifting from their elliptic path after a few rotations. This is because while very accurate, RK4 is not a symplectic method : it artificially loses or adds energy to the system which makes the orbits either spiral in or out.

## 3 Symplectic Integrators

Up to this point, we have formulated our mechanics problems exclusively using Newtonian mechanics. To properly understand what a symplectic integrator is and how it works, we must formulate our problems using Hamiltonian mechanics. To understand Hamiltonian mechanics, however, the most appropriate way is to first learn Lagrangian mechanics. As the saying goes, "To make an apple pie from scratch, one must first invent the universe."

### 3.1 Lagrangian Mechanics

Instead of calculating the dynamics of a system by directly summing the forces applied on it, Lagrangian mechanics instead uses the energy of the system. The Lagrangian is defined by:

$$
L = T - V
$$

Where $T$ is the kinetic energy, and $V$ is the potential energy.

And the action can be defined as:

$$
S = \int_{t_1}^{t_2}{L(\mathbf{q}, \dot{\mathbf{q}}, t) dt}
$$


Where :
- $\mathbf{q}$ represents the generalized coordinates
- ${\mathbf{\dot{q}}}$ is the generalized velocity

The principle of stationary action states that the path taken will always be the one where the action is stationary:

$$
\delta S = 0
$$

i.e.,

$$
\delta \int_{t_1}^{t_2}(T-V)dt = 0
$$

This naturally leads to the Euler Lagrange equation:

$$
\frac{d}{dt}(\frac{\partial L}{\partial \mathbf{\dot{q}}}) - \frac{\partial L}{\partial \mathbf{q}} = 0
$$

Which is the fundamental equation of motion in Lagrangian mechanics

### 3.2 Hamiltonian mechanics

Hamiltonian mechanics uses the same formalism as Lagrangian mechanics, but describe the state of the system as:

$$
(\mathbf{q},\mathbf{p})
$$

Where:
- $\mathbf{q}$ represents the generalized coordinate
- $\mathbf{p}$ is the momentum

Where the momentum is defined as:

$$
\mathbf{p} = \frac{\partial L}{\partial \dot{\mathbf{q}}}
$$

The Hamiltonian is obtained by a Legendre transform of the Lagrangian:

$$
H(\mathbf{q}, \mathbf{p},t) = \mathbf{p} \cdot \dot{\mathbf{q}} - L(\mathbf{q}, \dot{\mathbf{q}},t)
$$

The fundamental equations of motion are thus:

$$
\begin{cases}
\dot{\mathbf{q}} = \frac{\partial H}{\partial p} \\
\dot{\mathbf{p}} = -\frac{\partial H}{\partial q}
\end{cases}
$$

### 3.3 Two-Body reformulation

For our two-body case, the Hamiltonian formulation is:

$$
H = \mathbf{p} \cdot \dot{\mathbf{q}} - L(\mathbf{q}, \dot{\mathbf{q}},t )
$$

The generalized coordinates $q$ are:

$$
\mathbf{q} = \mathbf{r} = (\mathbf{r_1}, \mathbf{r_2}) = (x_1, y_1, x_2, y_2)
$$

And the Lagrangian is:

$$
L(\mathbf{q}, \dot{\mathbf{q}}, t) = T - V
$$

The kinetic energy is thus:

$$
T = \frac{1}{2} m_1 \lVert \dot{r_1} \rVert^2 + \frac{1}{2} m_2 \lVert \dot{r_2} \rVert^2
$$

i.e.,

$$
T = \frac{1}{2} m_1 \mathbf{\dot{{r_1}}} \cdot \mathbf{\dot{{r_1}}} +  \frac{1}{2} m_2 \mathbf{\dot{{r_2}}} \cdot \mathbf{\dot{{r_2}}}
$$

And the potential energy is purely gravitational:

$$
V = -G\frac{m_1 m_2}{\lVert \mathbf{r_2} - \mathbf{r_1} \rVert} 
$$

The Lagrangian is thus:

$$
L = \frac{1}{2} m_1 \lVert \dot{r_1} \rVert^2 + \frac{1}{2} m_2 \lVert \dot{r_2} \rVert^2 + G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert}
$$

And the canonical momenta is:

$$
\mathbf{p} =
\begin{pmatrix}
\mathbf{p_1} \\
\mathbf{p_2}
\end{pmatrix}
$$

Where:

$$
\begin{cases}
\mathbf{p_1} = \frac{\partial L}{\partial \dot{\mathbf{r_1}}} = m_1 \mathbf{\dot{r_1}} \\
\mathbf{p_2} = \frac{\partial L}{\partial \dot{\mathbf{r_2}}} = m_2 \mathbf{\dot{r_2}}
\end{cases}
$$

Which means the Hamiltonian is:

$$
H = m_1 \mathbf{\dot{r_1}} \cdot \mathbf{\dot{r_1}} +  m_2 \mathbf{\dot{r_2}} \cdot \mathbf{\dot{r_2}} - (\frac{1}{2} m_1 \lVert \dot{r_1} \rVert^2 + \frac{1}{2} m_2 \lVert \dot{r_2} \rVert^2 + G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert})
$$

i.e.,

$$
H = \frac{1}{2}m_1 \lVert \dot{r_1} \rVert^2 + \frac{1}{2}m_2 \lVert \dot{r_2} \rVert^2 - G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert}
$$

i.e.,

$$
H = \frac{\lVert p_1 \rVert^2}{2 m_1} + \frac{\lVert p_2 \rVert^2}{2 m_2} - G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert}
$$

And the equations of motion are:

$$
\begin{cases}
\mathbf{\dot{q}} = \frac{\partial H}{\partial \mathbf{p}} \\
\mathbf{\dot{p}} = -\frac{\partial H}{\partial \mathbf{q}}
\end{cases}
$$

i.e.,

$$
\begin{cases}
\mathbf{\dot{q}} = \frac{\partial }{\partial \mathbf{p}} (\frac{1}{2}m_1 (\frac{ \mathbf{p_1}}{m_1})^2 + \frac{1}{2}m_2 (\frac{\mathbf{p_2}}{m_2})^2 - G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert})\\
\mathbf{\dot{p}} = -\frac{\partial }{\partial \mathbf{q}} (\frac{1}{2}m_1 (\frac{ \mathbf{p_1}}{m_1})^2 + \frac{1}{2}m_2 (\frac{\mathbf{p_2}}{m_2})^2 - G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert})
\end{cases} 
$$

i.e.,

$$
\begin{cases}
\mathbf{\dot{q}} = 
\begin{pmatrix}
\frac{\mathbf{p_1}}{m_1} \\
\frac{\mathbf{p_2}}{m_2}
\end{pmatrix} \\
\mathbf{\dot{p}} = 
\begin{pmatrix}
 -Gm_1 m_2\frac{\partial }{\partial \mathbf{q_1}} (\frac{1}{\lVert r_2 - r_1 \rVert}) \\
 -Gm_1 m_2\frac{\partial }{\partial \mathbf{q_2}} (\frac{1}{\lVert r_2 - r_1 \rVert})
\end{pmatrix}
\end{cases} 
$$

The second equation is exactly:

$$
\begin{pmatrix}
\nabla_{r_1} (\frac{1}{\lVert r_2 - r_1 \rVert}) \\
\nabla_{r_2} (\frac{1}{\lVert r_2 - r_1 \rVert})
\end{pmatrix}
$$

i.e.,

$$
\mathbf{\dot{p}} = 
\begin{pmatrix}
Gm_1 m_2 \frac{\mathbf{r_2} - \mathbf{r_1}}{\lVert r_2 - r_1 \rVert^3}\\
 -Gm_1 m_2 \frac{\mathbf{r_2} - \mathbf{r_1}}{\lVert r_2 - r_1 \rVert^3}
\end{pmatrix}
$$

The equations of motion are thus, for the first object:

$$
\begin{cases}
\mathbf{\dot{q}_1} = \frac{\mathbf{p_1}}{m_1} \\
\mathbf{\dot{p}_1} = Gm_1 m_2 \frac{\mathbf{r_2} - \mathbf{r_1}}{\lVert r_2 - r_1 \rVert^3}
\end{cases}
$$

And for the second one:

$$
\begin{cases}
\mathbf{\dot{q}_2} = \frac{\mathbf{p_2}}{m_2} \\
\mathbf{\dot{p}_2} = -Gm_1 m_2 \frac{\mathbf{r_2} - \mathbf{r_1}}{\lVert r_2 - r_1 \rVert^3}
\end{cases}
$$

### 3.4 Symplectic Geometry

The reason behind the use of symplectic integrators lies in the specific geometry of Hamiltonian mechanics. Hamiltonian mechanics consider the dynamics of a system as a trajectory in phase space, whose coordinates are the generalized position and momenta:

$$
(\mathbf{q},\mathbf{p})
$$

In our orbital mechanics case, phase space is a symplectic space, which is a special kind of vector space equipped with a symplectic form: 

$$
\omega : \mathbb{V} \times \mathbb{V} \to \mathbb{R}
$$

This form is:

- Bilinear:

$$
\forall (x,y,z) \in \mathbb{V}^3 , \forall (a,b) \in \mathbb{R}^2 :
$$

$$
\begin{cases}
\omega(ax +by, z) = a\omega(x,z) + b\omega(y,z) \\
\omega(x ,ay + bz) = a\omega(x,y) + b\omega(x,z)
\end{cases}
$$

- Antisymmetric:

$$
\forall (u,v) \in \mathbb{V}^2 : \omega(u,v) = - \omega(v,u)
$$

- Non-degenerate:

$$
\text{Let } u \in \mathbb{V}:
$$

$$
\omega(u,v) = 0 \ \forall v \in \mathbb{V} \Rightarrow u = 0_{\mathbb{V}}
$$

The canonical symplectic form is:

$$
\omega = \sum_{i= 1}^{n}{dq_i \wedge dp_i}
$$

Or more compactly:

$$
\omega(x,y) = x^T J y
$$

Where:

$$
J =
\begin{pmatrix}
0 & I \\
 -I & 0
\end{pmatrix}
$$

### 3.5 Hamiltonian flow

The state of our system at any point in time can be represented using a single vector $z \in \mathbb{R}^{8}$ in phase space:

$$
\mathbf{z} = 
\begin{pmatrix}
\mathbf{q} \\
\mathbf{p}
\end{pmatrix}
$$

With $(q,p) \in \mathbb{R}^4 \times \mathbb{R}^4$.

From Hamilton's equations we know that:

$$
\dot{\mathbf{z}} = 
\begin{pmatrix}
\mathbf{\dot{q}} \\
\mathbf{\dot{p}}
\end{pmatrix} =
\begin{pmatrix}
\frac{\partial H}{\partial \mathbf{p}} \\
 -\frac{\partial H}{\partial \mathbf{q}}
\end{pmatrix}
$$

Given that the gradient of the Hamiltonian is:

$$
\nabla H =  
\begin{pmatrix}
\frac{\partial H}{\partial \mathbf{q}} \\
\frac{\partial H}{\partial \mathbf{p}}
\end{pmatrix}
$$

We can conclude that:

$$
\begin{pmatrix}
0 & I \\
 -I & 0
\end{pmatrix}
\begin{pmatrix}
\frac{\partial H}{\partial \mathbf{q}} \\
\frac{\partial H}{\partial \mathbf{p}}
\end{pmatrix} =
\begin{pmatrix}
\frac{\partial H}{\partial \mathbf{p}} \\
 -\frac{\partial H}{\partial \mathbf{q}}
\end{pmatrix}
$$

i.e.,

$$
\mathbf{\dot{z}} = J \nabla H(z)
$$

This defines the Hamiltonian flow:

$$
\phi_t(z_0) = z(t)
$$

Which is simply a function giving us the state of our system at a certain point in time _t_ given an initial state.

The Hamiltonian flow preserves the symplectic geometry of phase space:

$$
D \phi_t(z) ^T J D \phi_t(z) = J
$$

Any numerical approximation of the orbital trajectory must also preserve this structure in order to stay over long time periods.

### 3.6 Symplectic Euler

Notice that in our case, the Hamiltonian is simply the total energy of the system:

$$
H = T + V
$$

More precisely:

$$
H = T(\mathbf{p}) + V(\mathbf{q})
$$

Where:

$$
\begin{cases}
T(\mathbf{p}) = \frac{\lVert p_1 \rVert^2}{2 m_1} + \frac{\lVert p_2 \rVert^2}{2 m_2} \\
V(\mathbf{q}) = - G\frac{m_1 m_2}{\lVert r_2 - r_1 \rVert} 
\end{cases}
$$

This is the basis of the most basic symplectic integrator.

Regular Euler follows directly from the first order Taylor expansion of the function we're trying to approximate, as shown in the [Euler's Method](https://github.com/Mouad-Mehdi/computational-ballistics#22-eulers-method) section of my projectile motion project.

Symplectic Euler follow the exact same principle, but instead of applying Euler to the full system, we take advantage of the fact that the Hamiltonian is separable:

$$
H = T(\mathbf{p}) + V(\mathbf{q})
$$

Since Hamilton's equation are:

$$
\begin{cases}
\mathbf{\dot{q}} = \frac{\partial H}{\partial \mathbf{p}} \\
\mathbf{\dot{p}} = -\frac{\partial H}{\partial \mathbf{q}}
\end{cases}
$$

This is thus exactly:

$$
\begin{cases}
\mathbf{\dot{q}} = \frac{\partial T}{\partial \mathbf{p}} \\
\mathbf{\dot{p}} = -\frac{\partial V}{\partial \mathbf{q}}
\end{cases}
$$

Standard Euler would have us compute the position and momentum this way:

$$
\begin{cases}
\mathbf{q_{n+1}} = \mathbf{q_n} + h \nabla T(p_n) \\
\mathbf{p_{n+1}} = \mathbf{p_n} - h \nabla V (q_n)
\end{cases}
$$

The jacobian $D \phi_t$ of the standard Euler update does not, in general, satisfy:

$$
D \phi_t(z) ^T J D \phi_t(z) = J
$$

And is thus not symplectic.

Since the Hamiltonian is separable, we can decompose the flow into two distinct steps:

1. The kick

Consider only the Potential part of the Hamiltonian:

$$
H_V = V(q)
$$

Hamilton's equations then become:

$$
\begin{cases}
\mathbf{\dot{q}} = 0 \\
\mathbf{\dot{p}} = -\frac{\partial V}{\partial \mathbf{q}}
\end{cases}
$$

note $K$ the flow generated by this operation:

$$
K : (q,p) \mapsto (q, p - t \nabla V(q))
$$

2. The drift

Now consider only the Kinetic part of the Hamiltonian:

$$
H_T = T(p)
$$

Hamilton's equations then become:

$$
\begin{cases}
\mathbf{\dot{q}} = \frac{\partial T}{\partial \mathbf{p}} \\
\mathbf{\dot{p}} = 0
\end{cases}
$$

Note $D$ the flow generated by this operation:

$$
D_t : (q,p) \mapsto (q + t \nabla T(p),p)
$$

Combining these two steps give back the full map:

$$
\Phi_t = D_t \circ K_t
$$

Symplectic Euler simply take advantage of this fact and update the momentum (the Kick) then the position (the Drift)

$$
\begin{cases}
\mathbf{p_{n+1}} = \mathbf{p_n} - h \nabla V (q_n) \\
\mathbf{q_{n+1}} = \mathbf{q_n} + h \nabla T(p_{n+1})
\end{cases}
$$

This can be physically interpreted as:  
1. Kick : Update the momentum using the gravitational force 
2. drift : Update the position using the momentum

This directly correlates to the Symplectic Euler implementation I wrote:

```Python
# A symplectic Euler implementation 
# State vector is of form [q_1, q_2, p_1, p_2]
def symplectic_euler(grad_V, grad_T, a, b, h, initial):
    t = a
    state = initial.copy()
    points = []
    times = []
    while t < b :
        points.append(state)
        times.append(t)
        q_n = state[0:2]
        p_n = state[2:4]

        # Kick
        p_next = p_n - h * grad_V(q_n)
        # Drift
        q_next = q_n + h * grad_T(p_next)

        state = np.concatenate((q_next, p_next))
        t = t + h
    return np.array(times), np.array(points)
```

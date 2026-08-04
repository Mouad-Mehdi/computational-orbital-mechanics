# computational-orbital-mechanics

This project explores mathematical modelling and numerical simulation through the study of orbital mechanics.

## Features
- Analytically solving the 2 body problem and Binet's equation.
- Implemented RK4 to numerically solve the 2 body problem.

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
\theta _p = \operatorname{atan2}(e_y,e_x)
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

# computational-orbital-mechanics
An exploration of orbital mechanics through the lens of numerical analysis

## Features
- Analytically solving the 2 body problem and Binet's equation.
- Implemented RK4 to numerically solve the 2 body problem.

## Repository Structure

```text
.
├── images/                     # Figures used in the report/README
├── models/
│   └── two_body.py             # RK4 implementation of the problem
├── utils/
│   └── utilities.py            # Numerical solvers and helper functions
└── README.md                   # Project documentation
```

## Table of Contents
- [1. Two Body](#1-two-body)
    - [1.1 The orbit equation](#11-the-orbit-equation)
    - [1.2 RK4 Implementation](#12-rk4-implementation)

## 1. Two Body 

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
A cos(\theta - \theta _0) = A \cos(\theta) \cos(\theta _0) + A \sin(\theta) \sin(\theta _0)
$$

We can define:

$$
A \cos(\theta - \theta _0) = C_1 \cos(\theta) + C_2 \sin(\theta)
$$

Where:

$$
\begin{cases}
C_1 = A \cos(\theta _0) \\
C_2 = A \sin(\theta _0)
\end{cases}
$$

i.e.,

$$
C_1^2 + C_2^2 = A^2(\cos^2(\theta _0) + \sin^2(\theta _0))
$$

i.e.,

$$
A = \sqrt{C_1^2 + C_2^2}
$$

The equation thus becomes:

$$
u : \theta \mapsto \frac{GM}{h^2} + A \cos(\theta - \theta _0)
$$

i.e.,

$$
u(\theta) = \frac{GM}{h^2}( 1 + \frac{Ah^2}{GM} \cos(\theta - \theta _0) )
$$

Defining the eccentricity by:

$$
e = \frac{A h^2}{GM}
$$

And substituting into the solution:

$$
u(\theta) = \frac{GM}{h^2}( 1 + e \cos(\theta - \theta _0) )
$$

Which finally yields the orbital trajectory:

$$
r(\theta) = \frac{1}{u(\theta)} = \frac{h^2/GM}{1 + e \cos(\theta - \theta _0)}
$$

This analytical solution provide an exact expression of the orbit and will serve as a first benchmark to test our numerical methods.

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

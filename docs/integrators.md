---
title: "Time Integration Schemes"
layout: docs
---
# Summary of Implemented Time Integration Schemes
| Integration Type | Order of Accuracy | Advantage |
| :---: | :---: | :--- |
| Forward Euler | 1 | Simple implementation, low computational cost. |
| RK4 | 4 | More accurate while being stable. |
| Boris | 2 | Better accuracy for one field evaluation. Fast and stable. |
| Exponential | 1 | Handle stiff ODEs by splitting into two parts. |

---

---
# Standard Integration Schemes
**Forward Euler**

Forward Euler is an explicit numerical integration scheme that advances a given field in time.

$$
y^{n+1} = y^{n} + \Delta t \left( f(t^{n},y^{n}) \right)
$$

In this code base, we define an intermediate $\texttt{rhs}$ that is the same size as that of $\texttt{ParticleSet}$ and update it following the form above with $\texttt{dt}$ and $\texttt{ParticleSet}$. The newly updated $\texttt{ParticleSet}$ is returned.


**Fourth Order Runge-Kutta (RK4)**

Runge-Kutta is an implicit numerical integration scheme that advances a given field in time through multiple stages. In the instance of fourth order Runge-Kutta, there are four intermediate update stages to the function in time, prior to the final temporal update.

$$
\begin{aligned}
k_1 &= f(t^{n},y^{n}) \\
k_2 &= f\left( t^{n} + \frac{\Delta t}{2}, y^{n} + \frac{\Delta t}{2}k_1  \right) \\
k_3 &= f\left( t^{n} + \frac{\Delta t}{2}, y^{n} + \frac{\Delta t}{2}k_2  \right) \\
k_4 &= f(t^{n} + \Delta t, y^{n} + \Delta t \ k_3) \\
y^{n+1} &= y^{n} + \frac{\Delta t}{6}\left( k_1 + 2k_2 + 2k_3 + k_4 \right)
\end{aligned}
$$

In this code base, we define an intermediate state of the particles $\texttt{state_star}$ that is updated as the four intermediate function forms above with $\texttt{dt}$, the coefficient for the fractional $\texttt{dt}$ (this is defined as $\alpha = [0,1/2,1/2,1]$), and the $\texttt{rhs}$ that is similarly defined as that in forward Euler.

During each intermediate state update, we add to a quantity $\texttt{dq}$ that is storing the full update. Note that each $\texttt{dq}$ is updated following the corresponding coefficients of the full update step (this is defined as $\beta = [1/6,1/3,1/3,1/6]$).

Finally, the quantity is used to update the $\texttt{ParticleSet}$ that is returned.

---
# Lorentz-Type Integration Schemes
**Boris Method**

The Boris algorithm is a numerical integration scheme that advances charged particles in electric and magnetic fields under the Lorentz force, introduced by Jay Boris in 1970 [@boris1970relativistic]. This algorithm is central in time and second-order in space, utilizing a leapfrog structure.

Generally, the Boris algorithm applies a full electric acceleration in two half steps with a magnetic rotation applied in between.
Starting off, the algorithm drifts the particles by a half step in time,

$$
x^{n+(1/2)} = x^n + \frac{\Delta t}{2} \mathbf{u}^n / \gamma^n
$$

to then obtain the electric and magnetic fields acting on the particles at that point in time.

A half electric kick, or a half velocity update from the electric field, is computed as,

$$
\mathbf{u}^- = \mathbf{u}^n + \frac{q}{m}\frac{\Delta t}{2} \mathbf{E}
$$

The magnetic rotation is then applied. First, the Lorentz factor, $\gamma$, rotation vector, $\mathbf{t}$ (scaling of magnetic field), and scaled vector, $\mathbf{s}$ (keeps rotated speed exact), are calculated.

$$
\begin{aligned}
    \gamma^- &= \sqrt{1 + \left| \mathbf{u}^- \right|^2} \\
    \mathbf{t} &= \frac{q}{m}\frac{\Delta t}{2} \mathbf{B} / \gamma^- \\
    \mathbf{s} &= \frac{2\mathbf{t}}{1 + \left| \mathbf{t} \right|^2}
\end{aligned}
$$

such that the update to the velocity field due to the rotation is an update of an intermediate velocity, $\mathbf{u^\prime}$, from the pre-rotation but post kick velocity.

$$
\begin{aligned}
    \mathbf{u^\prime} &= \mathbf{u}^- + \mathbf{u}^- \times \mathbf{t} \\
    \mathbf{u^+} &= \mathbf{u}^- + \mathbf{u^\prime} \times \mathbf{s}
\end{aligned}
$$

The second electric kick is finally applied to fully update velocity,

$$
\mathbf{u}^{n+1} = \mathbf{u}^+ + \frac{q}{m}\frac{\Delta t}{2}\mathbf{E}
$$

And we complete the full position update with a drift from this second kick.

$$
x^{n+1} = x^{n+(1/2)} + \frac{\Delta t}{2} \mathbf{u}^{n+1} / \gamma^{n+1}
$$


---
# Implicit-Explicit Integration Schemes
## Exponential Method
Exponential time integration is a numerical integration method designed to solve stiff systems of ODEs via integrating the stiff linear part exactly (i.e. a zero nonlinear term), using matrix exponentials, while approximating the nonlinear component.
It is generally noted that the linear terms are generally responsible for stiffness in spectral simulations.

Different ETD methods arise by the different approximations one may apply to the integration.
Current implementations only provide a first order ETD scheme.

Note that the following descriptions of the ETD method is derived from the lecture notes of a numerical methods course at the University of Muenster[@gurevich2016exponential].

This methodology separates a nonlinear evolution equation into a linear, $\mathcal{L}$, and nonlinear, $\mathcal{N}(y)$, component:

$$
\partial_t y = \mathcal{L}y + \mathcal{N}(y)
$$

For simplicity, the linear operator, $\mathcal{L}$, will be rewritten as the scalar, $q$.
An integrating factor of $e^{-qt}$ is multiplied to both sides of the system and the full equation is integrated over a single time step, $\Delta t$.
The exact relation,

$$
\begin{aligned}
    \left( y(t^{n+1})e^{-q\Delta t} - y(t^n)\right) e^{-qt^n} &= \int_{t^n}^{t^n + \Delta t} e^{-qt} \mathcal{N}(y,t) dt \\
    y^{n+1} &= y^n e^{q\Delta t} + e^{q\Delta t} \int_0^{\Delta t} e^{-q\tau} \mathcal{N}(y(x,t^n + \tau), t^n + \tau) d\tau 
\end{aligned}
$$

arises and is the main subject of approximation--which leads to the various orders of accuracies of the various ETD schemes.

To design a first order accurate scheme, the  integral is approximated in the simplest manner such that $\mathcal{N}$ is constant when advancing in time,

$$
\mathcal{N} = \mathcal{N}^n + \mathcal{O}(\Delta t)
$$

resulting in the update equation:

$$
y^{n+1} = y^n e^{q\Delta t} + \mathcal{N}^n\frac{e^{q\Delta t} - 1}{q}
$$

Higher-order ETD schemes may be derived in a similar manner as is done for this first order approximation.

---

---
# Unit Tests for Order of Accuracy
**1D Linear Oscillator**

To confirm the implementations' order of accuracy, a unit test designed for a simple linear oscillator was applied to each time integration scheme.
For this simple system,

$$
\frac{dx}{dt} = u_x, \quad \frac{du_x}{dt} = -x, \quad \frac{dy}{dt} = \frac{du_y}{dt} = \frac{dz}{dt} = \frac{du_z}{dt} = 0
$$

with a known analytical solution of,

$$
\begin{aligned}
x(t) &= x_0\cos(t) + u_0 \sin(t) \\
u(t) &= -x_0 \sin(t) + u_0\cos(t)
\end{aligned}
$$

we run the given time integration scheme for three different $\Delta t$'s, with each consecutive $\Delta t$ half of the prior.
The $L_2$ errors for each simulation run was taken via the difference of simulation's respective solution and the corresponding analytical solution.
A linear least squares regression was conducted on the collection of logarithmic-scaled $\Delta t$ and $L_2$ error. The computed slope of this collection references the implemented order of accuracy, which is compared to the expected to some tolerance.

---
title: "Time Integration Schemes"
layout: docs
---
# Summary of Implemented Time Integration Schemes
| Integration Type | Order of Accuracy | Advantage |
| :---: | :---: | :--- |
| Forward Euler | 1 |
| RK4 | 4 |
| Boris | 2 |
| Exponential | 1 |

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

---
# Implicit-Explicit Integration Schemes
**Exponential Method**

The exponential integration method is a type of scheme that solves stiff differential equations via integrating the stiff linear part exactly (i.e. a zero nonlinear term), using matrix exponentials, while approximating the nonlinear components.
It is noted that generally for spectral simulations, the linear terms contribute to the stiffness of the ODE(s) [@gurevich2020expoential].

In this code base, exponential integration was implemented as a forward Euler exponential integration. Hence, we expect the implemented temporal scheme to be only first order accurate.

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

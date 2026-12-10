---
title: Medium
layout: docs
---

# Medium Types
Currently, analytic field models are available for use in Karkinos.

## Zero Field
Consider a medium in which there is no electric, $\mathbf{E}$, or magnetic, $\mathbf{B}$, fields anywhere.
Every dimensional component of both fields are set to zero.

$$
\mathbf{E} = 
\begin{bmatrix}
0 \\ 0 \\ 0
\end{bmatrix},
\quad
\mathbf{B} = 
\begin{bmatrix}
0 \\ 0 \\ 0
\end{bmatrix}
$$

This field model may be useful for testing.


## Linear Bubble
This model idealizes a blowout bubble that is moving along the $+z$ direction--there is a linear focusing towards the axis and a longitudinal field that accelerates electrons behind the bubble center.
All quantities are defined in normalized units and fields are set to zero outside of the bubble region.

In the code, this object consists of the bubble speed, $v_b$, initial position of the bubble center, $z_c$, bubble radius, $r$, and an arbitrary scaling factor to act on $\mathbf{E_z}$ for postprocessing, $k_E$.

The radius of the bubble is first calculated to ensure that for anything larger than the bubble, the fields are set to zero.

$$
\begin{aligned}
\xi &= z - z_{c0} - v_b t \\
r &= x^2 + y^2 + \xi^2
\end{aligned}
$$

Following this, the electric field at each position are defined as follows:

$$
\begin{aligned}
e_x = \frac{x}{4}  \quad &e_y = \frac{y}{4} \quad e_z = \frac{k_E\xi}{2} \\
b_x = \frac{y}{4} \quad &b_y = -\frac{x}{4} \quad b_z = 0
\end{aligned}
$$

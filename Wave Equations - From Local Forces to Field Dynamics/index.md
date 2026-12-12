# Wave Equations: From Local Forces to Field Dynamics

*From Newton's second law and infinitesimal elements to multivariable Taylor expansions, classical fields and matter waves.*

## 0. Introduction

A wave is not necessarily a moving object. It is the propagation of a disturbance through space and time. In a mechanical wave, neighbouring parts of a medium interact: the displacement of one part changes the forces acting on its neighbours, and those forces produce further motion.

The standard linear wave equation is

$$
\frac{\partial^2 u}{\partial t^2}
=c^2\left(
\frac{\partial^2u}{\partial x^2}
+\frac{\partial^2u}{\partial y^2}
+\frac{\partial^2u}{\partial z^2}
\right),
$$

where $c$ is the wave speed. But why do two spatial derivatives and two time derivatives appear? Why do the spatial derivatives add together? And why do different physical systems satisfy similar equations?

We will approach these questions in two ways:

1. **The physical approach:** apply Newton's second law to a small element, then relate the internal forces to the displacement.
2. **The mathematical approach:** derive multivariable Taylor expansions by following a parametrised path, then use them to obtain the continuum limit of a discrete wave model.

We will then examine how the same mathematical ideas appear in acoustics, elasticity, electromagnetism and quantum mechanics.

**Reading map**

- **Part I (Sections 1–6):** Local force balance, strings, longitudinal waves, scalar and vector continuum models, and realistic elasticity.
- **Part II (Sections 7–9):** Parametrised paths, the repeated chain rule, multivariable Taylor expansions and the discrete-to-continuum route.
- **Part III (Sections 10–13):** Travelling and standing waves, eigenfunctions, the Helmholtz equation and energy conservation.
- **Part IV (Sections 14–15):** Maxwell's equations and the Schrödinger equation.
- **Part V (Sections 16–17):** Related field equations and a concise synthesis.

Throughout the mechanical sections, spatial coordinates initially label the equilibrium positions of material elements. For small deformations, the distinction between equilibrium and current coordinates can be neglected to first order. The field $u$ is a scalar displacement unless explicitly written as a vector $\mathbf u$.

---

# Part I — The physical origin of mechanical wave equations

## 1. The essential idea in one dimension

### 1.1. Newton's second law for a small element

Take an element of a continuous medium between $x$ and $x+\Delta x$, with mass $m_{\mathrm{el}}$.

Let $F(x,t)$ denote the signed internal force transmitted across the cross-section at $x$, defined so that a positive value acts in the positive displacement direction on the element to its left. The left and right boundaries of our element therefore contribute $-F(x,t)$ and $F(x+\Delta x,t)$, respectively.

The net force on the element is

$$
\Delta F=F(x+\Delta x,t)-F(x,t).
$$

Newton's second law gives

$$
\boxed{\Delta F=m_{\mathrm{el}}a.}
$$

Here $\Delta F$ denotes the difference of the two boundary forces, i.e. the net force on the element, not the change of a force with time.

If $u(x,t)$ is the displacement of a material point, its acceleration is

$$
a=\frac{\partial^2u}{\partial t^2}.
$$

For a sufficiently small element, its acceleration is approximately uniform. More precisely, the total inertial term is the integral of mass density times acceleration over the element; its leading-order value is $m_{\mathrm{el}}u_{tt}(x,t)$.

Using the definition of a spatial derivative, or a first-order Taylor expansion,

$$
F(x+\Delta x,t)
=F(x,t)+\frac{\partial F}{\partial x}\Delta x
+o(\Delta x).
$$

Therefore,

$$
\Delta F=\frac{\partial F}{\partial x}\Delta x
+o(\Delta x).
$$

Keeping the leading-order terms, we obtain the central relation

$$
\boxed{
\frac{\partial F}{\partial x}\Delta x
=m_{\mathrm{el}}\frac{\partial^2u}{\partial t^2}.
}
$$

This is simply $F_{\mathrm{net}}=ma$ applied to a small material element. The important point is that the net force is a **spatial difference of internal forces**.

Let $\mu$ be the linear mass density, measured in $\mathrm{kg\,m^{-1}}$. For a uniform medium,

$$
m_{\mathrm{el}}=\mu\Delta x.
$$

Substituting into the force equation, dividing by $\Delta x$ and taking the limit $\Delta x\to0$ gives

$$
\boxed{
\frac{\partial F}{\partial x}
=\mu\frac{\partial^2u}{\partial t^2}.
}
\tag{1}
$$

The units on both sides are $\mathrm{N\,m^{-1}}$:

$$
\left[\frac{\partial F}{\partial x}\right]
=\frac{\mathrm N}{\mathrm m},
\qquad
[\mu u_{tt}]=\frac{\mathrm{kg}}{\mathrm m}\frac{\mathrm m}{\mathrm{s^2}}
=\frac{\mathrm N}{\mathrm m}.
$$

Equation (1) is the dynamical starting point for the following one-dimensional mechanical models. We have not yet assumed a particular elastic law or even introduced a wave speed.

### 1.2. From internal force to the wave equation

To close the equation, we need a **constitutive relation**: a physical law telling us how the internal force depends on deformation.

Suppose the displacement is small enough that the internal force is linear in the displacement gradient:

$$
F=K_1\frac{\partial u}{\partial x},
$$

where $K_1$ is a constant with units of force (N). The displacement gradient is dimensionless.

Substituting into (1),

$$
\frac{\partial}{\partial x}
\left(K_1\frac{\partial u}{\partial x}\right)
=\mu\frac{\partial^2u}{\partial t^2}.
$$

For a uniform medium, $K_1$ is independent of $x$. Hence

$$
K_1\frac{\partial^2u}{\partial x^2}
=\mu\frac{\partial^2u}{\partial t^2}.
$$

Define

$$
c^2=\frac{K_1}{\mu}.
$$

We obtain

$$
\boxed{
\frac{\partial^2u}{\partial x^2}
=\frac{1}{c^2}\frac{\partial^2u}{\partial t^2}.
}
\tag{2}
$$

The general physical structure is

$$
u
\;\longrightarrow\;
\frac{\partial u}{\partial x}
\;\longrightarrow\;
F
\;\longrightarrow\;
\frac{\partial F}{\partial x}
\;\longrightarrow\;
\frac{\partial^2u}{\partial t^2}.
$$

The first spatial derivative describes local deformation. The second arises because neighbouring internal forces are different. Newton's second law connects that difference to acceleration.

For a constant displacement, there is no deformation. For a linear displacement $u=ax+b$, the deformation is uniform, so the internal force is constant and the interior acceleration vanishes. Local acceleration appears when the internal force varies from place to place.

---

## 2. Example I: transverse waves on a stretched string

### 2.1. Force on a string element

Consider a perfectly flexible string with equilibrium along the $x$-axis, uniform linear mass density $\mu$, and equilibrium tension $T_0$. Let $u(x,t)$ denote the transverse displacement.

In the small-oscillation model, material points move approximately vertically. Let $T(x,t)$ denote the local tension, and $\theta(x,t)$ the angle between the tangent to the string and the positive $x$-axis.

The vertical component of tension transmitted across a section is

$$
F(x,t)=T(x,t)\sin\theta(x,t).
$$

For an element between $x$ and $x+\Delta x$, the net vertical force is

$$
\Delta F
=(T\sin\theta)_{x+\Delta x}
-(T\sin\theta)_x.
$$

Applying exactly the relation from Section 1,

$$
\frac{\partial}{\partial x}(T\sin\theta)\Delta x
=\mu\Delta x\frac{\partial^2u}{\partial t^2}.
$$

Taking the element limit,

$$
\boxed{
\frac{\partial}{\partial x}(T\sin\theta)
=\mu\frac{\partial^2u}{\partial t^2}.
}
\tag{3}
$$

### 2.2. Relating the force to the displacement

The tangent to the string gives

$$
\tan\theta=\frac{\partial u}{\partial x}.
$$

By the trigonometric identity

$$
\sin\theta=\frac{\tan\theta}{\sqrt{1+\tan^2\theta}},
$$

we have

$$
\sin\theta=
\frac{\partial u/\partial x}
{\sqrt{1+(\partial u/\partial x)^2}}.
$$

Thus, before linearising the geometry, the transverse force balance under the prescribed purely transverse motion is

$$
\mu u_{tt}
=\frac{\partial}{\partial x}
\left(\frac{T u_x}{\sqrt{1+u_x^2}}\right).
$$

This is not a complete finite-amplitude string model: in general, longitudinal motion and the evolution of tension must also be considered. In such a model, the tangent must be computed from the full deformed position.

For the usual small-slope approximation,

$$
\left|\frac{\partial u}{\partial x}\right|\ll1,
$$

the square root is approximately one and the tension is approximately its equilibrium value:

$$
F=T\sin\theta\simeq T_0\frac{\partial u}{\partial x}.
$$

The vertical force balance becomes

$$
T_0\frac{\partial^2u}{\partial x^2}
=\mu\frac{\partial^2u}{\partial t^2}.
$$

Therefore,

$$
\boxed{
u_{tt}=c^2u_{xx},
\qquad
c=\sqrt{\frac{T_0}{\mu}}.
}
$$

The restoring force comes from the difference of vertical tension components at the two ends of an element. A straight but uniformly tilted section has no net transverse force if its tension is uniform. A curved section does.

The small-slope approximation is more important here than merely having a small displacement amplitude: a short-wavelength disturbance can have a large slope even when its amplitude is small.

---

## 3. Example II: longitudinal waves

### 3.1. A thin elastic rod

Consider a uniform thin rod with equilibrium cross-sectional area $A$ (in $\mathrm{m^2}$), mass density $\rho$ (in $\mathrm{kg\,m^{-3}}$), and Young's modulus $E$ (in Pa).

This time $u(x,t)$ is the displacement parallel to the rod. The actual position of the material point is

$$
X(x,t)=x+u(x,t).
$$

An element originally of length $\Delta x$ has deformed length

$$
L=\Delta x+u(x+\Delta x,t)-u(x,t).
$$

Its extension is

$$
\Delta L=u(x+\Delta x,t)-u(x,t).
$$

The longitudinal engineering strain is

$$
\varepsilon=\lim_{\Delta x\to0}\frac{\Delta L}{\Delta x}
=\frac{\partial u}{\partial x}.
$$

Positive strain describes extension; negative strain describes compression.

In the linear elastic regime, Hooke's law gives the axial stress

$$
\sigma=E\varepsilon=E\frac{\partial u}{\partial x}.
$$

Stress is force per unit area. Taking tensile stress as positive,

$$
\boxed{F=A\sigma=EA\frac{\partial u}{\partial x}.}
$$

The mass of the element is

$$
m_{\mathrm{el}}=\rho A\Delta x.
$$

Using our fundamental force-difference relation,

$$
\frac{\partial F}{\partial x}\Delta x
=\rho A\Delta x\frac{\partial^2u}{\partial t^2}.
$$

Cancel $\Delta x$ and substitute the constitutive relation:

$$
\frac{\partial}{\partial x}
\left(EA\frac{\partial u}{\partial x}\right)
=\rho A\frac{\partial^2u}{\partial t^2}.
$$

For constant $E$ and $A$,

$$
EAu_{xx}=\rho Au_{tt}.
$$

Cancelling $A$, we obtain

$$
\boxed{
u_{tt}=\frac{E}{\rho}u_{xx},
\qquad
c=\sqrt{\frac{E}{\rho}}.
}
$$

The restoring force is now due to compression and extension rather than the angle of tension. No small-angle approximation is needed; small strain and linear elasticity are still required. This is the long-wavelength extensional mode of a slender rod with freely contracting sides, not the general longitudinal wave speed in a bulk solid.

### 3.2. A fluid: compression and pressure

A fluid resists changes in volume through its bulk modulus $K$ (Pa). For small adiabatic disturbances about a uniform equilibrium, define

$$
K=-V\left(\frac{\partial p}{\partial V}\right)_{s},
$$

where $s$ denotes fixed specific entropy in this thermodynamic derivative. To first order,

$$
p'=-K\frac{\Delta V}{V_0},
$$

where $p'=p-p_0$ is the pressure perturbation relative to the equilibrium pressure $p_0$.

For a one-dimensional element of fixed equilibrium cross-sectional area $A$,

$$
V_0=A\Delta x,
\qquad
\Delta V=A[u(x+\Delta x,t)-u(x,t)].
$$

Taking the element limit,

$$
\frac{\Delta V}{V_0}\longrightarrow u_x,
\qquad
\boxed{p'=-Ku_x.}
$$

Pressure is compressive, so the pressure force on the left end acts to the right and the pressure force on the right end acts to the left. The net force is

$$
\Delta F=A[p(x,t)-p(x+\Delta x,t)].
$$

Using our sign convention for transmitted internal force, $F=-Ap$. Consequently,

$$
\frac{\partial}{\partial x}(-Ap)\Delta x
=\rho A\Delta x\,u_{tt}.
$$

The equilibrium pressure is uniform. Cancelling $A\Delta x$ gives

$$
-\frac{\partial p'}{\partial x}=\rho u_{tt}.
$$

Substituting $p'=-Ku_x$,

$$
\boxed{
u_{tt}=\frac{K}{\rho}u_{xx},
\qquad
c=\sqrt{\frac{K}{\rho}}.
}
$$

For an ideal gas undergoing an isentropic compression, $pV^\gamma$ is constant for a fixed mass. Differentiating,

$$
V\frac{dp}{dV}=-\gamma p.
$$

Therefore $K=\gamma p_0$, with $\gamma$ the ratio of specific heats, and

$$
c=\sqrt{\frac{\gamma p_0}{\rho}}
=\sqrt{\frac{\gamma RT}{M}},
$$

where $R$ is the molar gas constant, $T$ the absolute temperature, and $M$ the molar mass.

### 3.3. Comparison of the one-dimensional models

| Model | Signed internal force $F$ (N) | Linear density (kg/m) | Wave speed |
|---|---|---|---|
| String, transverse | $T_0u_x$ | $\mu$ | $\sqrt{T_0/\mu}$ |
| Slender rod, longitudinal | $EAu_x$ | $\rho A$ | $\sqrt{E/\rho}$ |
| Fluid, longitudinal | $KAu_x$ (pressure perturbation) | $\rho A$ | $\sqrt{K/\rho}$ |

The three models share the same dynamical equation. What changes is the constitutive relation.

---

## 4. Generalisation to three dimensions: a scalar displacement

### 4.1. From force to force per unit area

Take a rectangular element with side lengths $\Delta x$, $\Delta y$ and $\Delta z$:

$$
\Delta V=\Delta x\Delta y\Delta z,
\qquad
m_{\mathrm{el}}=\rho\Delta V.
$$

First consider a simplified scalar mechanical model, where motion is described by a single displacement $u(x,y,z,t)$ along a specified direction.

There are now three pairs of opposite faces. Define $S_x,S_y,S_z$ as the signed force **per unit area**, projected onto the chosen displacement direction, on positive-normal faces perpendicular to the $x$, $y$ and $z$ axes respectively.

The face areas are

$$
A_x=\Delta y\Delta z,
\qquad
A_y=\Delta x\Delta z,
\qquad
A_z=\Delta x\Delta y.
$$

The relation between force and these quantities is

$$
\boxed{
F^{(x)}=S_xA_x,
\qquad
F^{(y)}=S_yA_y,
\qquad
F^{(z)}=S_zA_z.
}
$$

For a sufficiently small face, these expressions give the leading-order force on that face. Exactly, the force is the integral of the force per unit area over the face.

Equivalently, $S_i=F^{(i)}/A_i$ in the small-face limit. This is the force per unit area, not the force itself.

The units are

$$
[S_i]=\mathrm{N\,m^{-2}}=\mathrm{Pa},
\qquad [S_iA_i]=\mathrm N.
$$

The superscript $(x)$ identifies the pair of faces, not necessarily the direction of the force.

### 4.2. Applying Newton's second law

The essential idea is unchanged:

$$
\Delta F^{(x)}+\Delta F^{(y)}+\Delta F^{(z)}
=m_{\mathrm{el}}a.
$$

For the pair perpendicular to the $x$-axis,

$$
\Delta F^{(x)}
=[S_x(x+\Delta x,y,z,t)-S_x(x,y,z,t)]A_x.
$$

Using the same first-order spatial difference as before,

$$
\begin{aligned}
\Delta F^{(x)}
&\simeq\frac{\partial S_x}{\partial x}\Delta x\,A_x\\
&=\frac{\partial S_x}{\partial x}\Delta x\Delta y\Delta z\\
&=\frac{\partial S_x}{\partial x}\Delta V.
\end{aligned}
$$

Similarly,

$$
\Delta F^{(y)}\simeq\frac{\partial S_y}{\partial y}\Delta V,
\qquad
\Delta F^{(z)}\simeq\frac{\partial S_z}{\partial z}\Delta V.
$$

Why is there a volume rather than an area in the final expression? The derivative describes the change in traction per unit distance. Multiplying by the distance between the faces and then by the face area gives a volume:

$$
\underbrace{\frac{\partial S_i}{\partial x_i}}_{\mathrm{N\,m^{-3}}}
\underbrace{\Delta x_i}_{\mathrm m}
\underbrace{A_i}_{\mathrm{m^2}}
=\underbrace{\Delta F^{(i)}}_{\mathrm N}\quad\text{(leading order).}
$$

Substitute all three force differences into Newton's second law:

$$
\left(
\frac{\partial S_x}{\partial x}
+\frac{\partial S_y}{\partial y}
+\frac{\partial S_z}{\partial z}
\right)\Delta V
=\rho\Delta V\frac{\partial^2u}{\partial t^2}.
$$

Divide by $\Delta V$ and take the infinitesimal limit:

$$
\boxed{
\frac{\partial S_x}{\partial x}
+\frac{\partial S_y}{\partial y}
+\frac{\partial S_z}{\partial z}
=\rho\frac{\partial^2u}{\partial t^2}.
}
\tag{4}
$$

Both sides have units of force per unit volume, $\mathrm{N\,m^{-3}}$.

This is precisely the three-dimensional extension of

$$
\frac{\partial F}{\partial x}=\mu u_{tt}.
$$

### 4.3. Introduce the simplest isotropic linear constitutive relation

Suppose the force on each pair of faces is proportional to the displacement gradient in the corresponding normal direction:

$$
S_x=C\frac{\partial u}{\partial x},
\qquad
S_y=C\frac{\partial u}{\partial y},
\qquad
S_z=C\frac{\partial u}{\partial z},
$$

where $C$ is a positive stiffness parameter measured in Pa. We have assumed a scalar model with equal stiffness in all three spatial directions and no gradient cross-coupling.

Substituting into (4),

$$
\frac{\partial}{\partial x}\left(C\frac{\partial u}{\partial x}\right)
+\frac{\partial}{\partial y}\left(C\frac{\partial u}{\partial y}\right)
+\frac{\partial}{\partial z}\left(C\frac{\partial u}{\partial z}\right)
=\rho\frac{\partial^2u}{\partial t^2}.
$$

For constant $C$,

$$
C\left(
\frac{\partial^2u}{\partial x^2}
+\frac{\partial^2u}{\partial y^2}
+\frac{\partial^2u}{\partial z^2}
\right)
=\rho\frac{\partial^2u}{\partial t^2}.
$$

Let $c^2=C/\rho$. Then

$$
\boxed{
\frac{\partial^2u}{\partial x^2}
+\frac{\partial^2u}{\partial y^2}
+\frac{\partial^2u}{\partial z^2}
=\frac{1}{c^2}\frac{\partial^2u}{\partial t^2}.
}
\tag{5}
$$

Notice that there are no mixed spatial derivatives. This follows from our particular constitutive relation, not from Newton's second law alone. If, for instance, $S_x=C_{xx}u_x+C_{xy}u_y$, differentiating $S_x$ with respect to $x$ also produces a mixed derivative $u_{xy}$.

### 4.4. Operator notation

Now that the component form is established, define

$$
\mathbf S=(S_x,S_y,S_z),
\qquad
\nabla u=
\begin{pmatrix}u_x\\u_y\\u_z\end{pmatrix}.
$$

The divergence of $\mathbf S$ is defined by

$$
\nabla\cdot\mathbf S
=\frac{\partial S_x}{\partial x}
+\frac{\partial S_y}{\partial y}
+\frac{\partial S_z}{\partial z}.
$$

Then (4) and the constitutive relation become

$$
\nabla\cdot\mathbf S=\rho u_{tt},
\qquad
\mathbf S=C\nabla u.
$$

Combining them,

$$
\boxed{\nabla\cdot(C\nabla u)=\rho u_{tt}.}
$$

If $C$ is constant, introduce the Laplacian:

$$
\nabla^2u=\nabla\cdot(\nabla u)
=u_{xx}+u_{yy}+u_{zz}.
$$

Thus the standard three-dimensional scalar wave equation is

$$
\boxed{\nabla^2u=\frac{1}{c^2}u_{tt}.}
$$

The gradient measures how displacement varies locally. The divergence measures the net outward variation of the transmitted internal-force quantities. Together they quantify the net force per unit volume produced by local deformation.

---

## 5. Generalisation to three dimensions: a vector displacement

The previous derivation extends almost word for word to a vector field. The difference is that the forces on faces now have three components each.

### 5.1. Vector displacement and the three face tractions

Let

$$
\mathbf u(x,y,z,t)=
\begin{pmatrix}u\\v\\w\end{pmatrix}.
$$

The three components give the displacement along the $x$, $y$ and $z$ axes.

Define $\mathbf S_x,\mathbf S_y,\mathbf S_z$ as the **traction vectors** (force per unit area) on the positive-normal faces perpendicular to the respective axes. For example,

$$
\mathbf S_x=
\begin{pmatrix}
\sigma_{xx}\\
\sigma_{yx}\\
\sigma_{zx}
\end{pmatrix}.
$$

The first subscript of $\sigma_{ij}$ denotes the force direction, and the second denotes the face-normal direction.

As in the scalar case,

$$
\boxed{
\mathbf F^{(x)}=A_x\mathbf S_x,
\qquad
\mathbf F^{(y)}=A_y\mathbf S_y,
\qquad
\mathbf F^{(z)}=A_z\mathbf S_z.
}
$$

These give the positive-face forces to leading order; the corresponding negative-normal face has the opposite traction evaluated at its own position. Equivalently, $\mathbf S_i=\mathbf F^{(i)}/A_i$ in the small-face limit. Each component of $\mathbf S_i$ has units of Pa, whereas each component of $\mathbf F^{(i)}$ has units of N.

### 5.2. Newton's second law

Exactly as in Section 4, the three pairs of opposite faces make the following contributions, to leading order:

$$
\begin{aligned}
\Delta\mathbf F^{(x)}
&\simeq\frac{\partial\mathbf S_x}{\partial x}\Delta V,\\
\Delta\mathbf F^{(y)}
&\simeq\frac{\partial\mathbf S_y}{\partial y}\Delta V,\\
\Delta\mathbf F^{(z)}
&\simeq\frac{\partial\mathbf S_z}{\partial z}\Delta V.
\end{aligned}
$$

Newton's second law is

$$
\sum_i\Delta\mathbf F^{(i)}
=m_{\mathrm{el}}\frac{\partial^2\mathbf u}{\partial t^2}.
$$

Since $m_{\mathrm{el}}=\rho\Delta V$,

$$
\left(
\frac{\partial\mathbf S_x}{\partial x}
+\frac{\partial\mathbf S_y}{\partial y}
+\frac{\partial\mathbf S_z}{\partial z}
\right)\Delta V
=\rho\Delta V\frac{\partial^2\mathbf u}{\partial t^2}.
$$

Cancelling $\Delta V$ and taking the element limit,

$$
\boxed{
\frac{\partial\mathbf S_x}{\partial x}
+\frac{\partial\mathbf S_y}{\partial y}
+\frac{\partial\mathbf S_z}{\partial z}
=\rho\frac{\partial^2\mathbf u}{\partial t^2}.
}
\tag{6}
$$

This is the vector version of (4). The derivation has not changed; only the type of the quantities has changed from scalar to vector.

### 5.3. The simplest uncoupled vector wave model

Again, begin with the simplest constitutive relation:

$$
\mathbf S_x=C\frac{\partial\mathbf u}{\partial x},
\qquad
\mathbf S_y=C\frac{\partial\mathbf u}{\partial y},
\qquad
\mathbf S_z=C\frac{\partial\mathbf u}{\partial z}.
$$

For example,

$$
\mathbf S_x=C
\begin{pmatrix}u_x\\v_x\\w_x\end{pmatrix}.
$$

Substituting into (6), for constant $C$,

$$
C\left(
\frac{\partial^2\mathbf u}{\partial x^2}
+\frac{\partial^2\mathbf u}{\partial y^2}
+\frac{\partial^2\mathbf u}{\partial z^2}
\right)
=\rho\frac{\partial^2\mathbf u}{\partial t^2}.
$$

With $c^2=C/\rho$,

$$
\boxed{
\nabla^2\mathbf u
=\frac{1}{c^2}\frac{\partial^2\mathbf u}{\partial t^2}.
}
$$

The vector Laplacian acts component by component in Cartesian coordinates:

$$
\nabla^2\mathbf u=
\begin{pmatrix}\nabla^2u\\\nabla^2v\\\nabla^2w\end{pmatrix}.
$$

Hence this model contains three independent scalar wave equations with the same speed.

**Important qualification.** This is an illustrative vector model, not the constitutive law of a general elastic solid. In particular, its stress matrix would be $C$ times the displacement gradient, which need not be symmetric and would respond to infinitesimal rigid rotation. Ordinary elasticity instead uses symmetric strain and stress. A physically realistic bulk solid supports coupled components and generally has distinct longitudinal and transverse wave speeds.

### 5.4. Stress tensor and the general momentum equation

Collect the three traction vectors as columns of a matrix:

$$
\boldsymbol\sigma=
\begin{pmatrix}
\sigma_{xx}&\sigma_{xy}&\sigma_{xz}\\
\sigma_{yx}&\sigma_{yy}&\sigma_{yz}\\
\sigma_{zx}&\sigma_{zy}&\sigma_{zz}
\end{pmatrix}.
$$

This is the stress tensor. On a face with unit normal $\mathbf n$, the traction is $\boldsymbol\sigma\mathbf n$. The force on a small area $dA$ is consequently $d\mathbf F=\boldsymbol\sigma\mathbf n\,dA$.

Expanding (6) by components gives

$$
\begin{aligned}
\rho u_{tt}&=\frac{\partial\sigma_{xx}}{\partial x}
+\frac{\partial\sigma_{xy}}{\partial y}
+\frac{\partial\sigma_{xz}}{\partial z},\\
\rho v_{tt}&=\frac{\partial\sigma_{yx}}{\partial x}
+\frac{\partial\sigma_{yy}}{\partial y}
+\frac{\partial\sigma_{yz}}{\partial z},\\
\rho w_{tt}&=\frac{\partial\sigma_{zx}}{\partial x}
+\frac{\partial\sigma_{zy}}{\partial y}
+\frac{\partial\sigma_{zz}}{\partial z}.
\end{aligned}
$$

The three right-hand sides define the divergence of the stress tensor. Therefore,

$$
\boxed{\nabla\cdot\boldsymbol\sigma=\rho\mathbf u_{tt}.}
\tag{7}
$$

Our convention is $(\nabla\cdot\boldsymbol\sigma)_i=\sum_j\partial_j\sigma_{ij}$.

If a body force $\mathbf b$ per unit volume is present, it simply adds to the right-hand side of the force balance:

$$
\rho\mathbf u_{tt}=\nabla\cdot\boldsymbol\sigma+\mathbf b.
$$

For example, the gravitational body-force density is $\rho\mathbf g$. Equation (7) is the general linearised local balance of momentum with no body force; for finite deformations the full material acceleration and consistent reference/current stress descriptions are required.

### 5.5. Summary of the central derivation

| Description | 1D scalar displacement | 3D scalar displacement | 3D vector displacement |
|---|---|---|---|
| Displacement | $u$ | $u$ | $\mathbf u$ |
| Internal force description | $F$ (N) | $S_i$ (Pa) | $\mathbf S_i$ (Pa) |
| Mass of element | $\mu\Delta x$ | $\rho\Delta V$ | $\rho\Delta V$ |
| Local momentum balance | $F_x=\mu u_{tt}$ | $\sum_i\partial_iS_i=\rho u_{tt}$ | $\sum_i\partial_i\mathbf S_i=\rho\mathbf u_{tt}$ |
| Compact form in 3D | — | $\nabla\cdot\mathbf S=\rho u_{tt}$ | $\nabla\cdot\boldsymbol\sigma=\rho\mathbf u_{tt}$ |

The central principle is

$$
\boxed{\text{Net force on a material element}=\text{mass of element}\times\text{acceleration}.}
$$

The geometry of the element determines which spatial derivatives are summed. The constitutive law determines which displacement derivatives occur and what the wave speeds are.

---

## 6. Physically realistic three-dimensional media

### 6.1. Isotropic elastic solids

A three-dimensional solid can change both volume and shape. Its response therefore cannot generally be described by a single stiffness constant.

Write $x_1=x$, $x_2=y$, $x_3=z$ and $\mathbf u=(u_1,u_2,u_3)=(u,v,w)$. The infinitesimal strain tensor is

$$
\varepsilon_{ij}=\frac12
\left(\frac{\partial u_i}{\partial x_j}
+\frac{\partial u_j}{\partial x_i}\right).
$$

Its diagonal components describe extension or compression:

$$
\varepsilon_{xx}=u_x,
\quad \varepsilon_{yy}=v_y,
\quad \varepsilon_{zz}=w_z.
$$

An off-diagonal component such as

$$
\varepsilon_{xy}=\frac12(u_y+v_x)
$$

describes shear. Symmetrising the displacement gradient removes its antisymmetric part, which represents infinitesimal local rotation rather than strain.

The fractional volume change to first order is the trace:

$$
D=\varepsilon_{xx}+\varepsilon_{yy}+\varepsilon_{zz}
=u_x+v_y+w_z=\nabla\cdot\mathbf u.
$$

For a homogeneous isotropic linear elastic solid, the three-dimensional Hooke's law is

$$
\boxed{
\sigma_{ij}=\lambda D\delta_{ij}+2G\varepsilon_{ij},
}
$$

where $\lambda$ and $G$ are Lamé constants (Pa), $G$ is the shear modulus, and $\delta_{ij}$ is the Kronecker delta ($1$ if $i=j$, otherwise $0$).

For example,

$$
\begin{aligned}
\sigma_{xx}&=\lambda D+2G u_x,\\
\sigma_{xy}&=G(u_y+v_x),\\
\sigma_{xz}&=G(u_z+w_x).
\end{aligned}
$$

Apply the same momentum equation as in Section 5 to the $x$ component:

$$
\rho u_{tt}
=\partial_x\sigma_{xx}
+\partial_y\sigma_{xy}
+\partial_z\sigma_{xz}.
$$

Substituting the stresses,

$$
\begin{aligned}
\rho u_{tt}
&=\lambda D_x+2G u_{xx}
+G(u_{yy}+v_{xy})+G(u_{zz}+w_{xz})\\
&=G(u_{xx}+u_{yy}+u_{zz})
+(\lambda+G)(u_{xx}+v_{xy}+w_{xz})\\
&=G\nabla^2u+(\lambda+G)D_x.
\end{aligned}
$$

The $y$ and $z$ components follow by the same calculation:

$$
\rho v_{tt}=G\nabla^2v+(\lambda+G)D_y,
\qquad
\rho w_{tt}=G\nabla^2w+(\lambda+G)D_z.
$$

Combining:

$$
\boxed{
\rho\mathbf u_{tt}
=G\nabla^2\mathbf u
+(\lambda+G)\nabla(\nabla\cdot\mathbf u).
}
\tag{8}
$$

This is the **Navier–Cauchy equation** of homogeneous isotropic linear elastodynamics. The mixed derivatives appear naturally due to the physically correct three-dimensional stress–strain coupling.

### 6.2. Longitudinal and transverse waves in a bulk solid

Consider a plane disturbance

$$
\mathbf u=\mathbf U e^{i(\mathbf k\cdot\mathbf r-\omega t)},
$$

where $\mathbf U$ is a constant polarisation vector, $\mathbf k$ the wave vector, $k=|\mathbf k|$, and $\omega$ the angular frequency. Physical displacements are the real parts.

Differentiation gives

$$
\mathbf u_{tt}=-\omega^2\mathbf u,
\quad
\nabla^2\mathbf u=-k^2\mathbf u,
\quad
\nabla(\nabla\cdot\mathbf u)
=-\mathbf k(\mathbf k\cdot\mathbf U)e^{i(\mathbf k\cdot\mathbf r-\omega t)}.
$$

Substitution into (8) yields

$$
\rho\omega^2\mathbf U
=Gk^2\mathbf U+(\lambda+G)\mathbf k(\mathbf k\cdot\mathbf U).
$$

For a longitudinal wave, $\mathbf U$ is parallel to $\mathbf k$, and $\mathbf k(\mathbf k\cdot\mathbf U)=k^2\mathbf U$. Hence

$$
\boxed{c_L=\frac{\omega}{k}=\sqrt{\frac{\lambda+2G}{\rho}}
=\sqrt{\frac{K+4G/3}{\rho}}.}
$$

Here $K=\lambda+2G/3$ is the bulk modulus.

For a transverse wave, $\mathbf k\cdot\mathbf U=0$. Hence

$$
\boxed{c_T=\sqrt{\frac{G}{\rho}}.}
$$

These are the compressional (P) and shear (S) wave speeds in an unbounded isotropic solid. The thin-rod speed $\sqrt{E/\rho}$ from Section 3 applies under different geometrical and stress constraints.

### 6.3. Three-dimensional sound waves

An ideal fluid has no static shear stiffness. Its stress perturbation is purely isotropic and compressive:

$$
\boldsymbol\sigma'=-p'\mathbf I,
$$

where $\mathbf I$ is the identity matrix. Thus the linearised momentum equation becomes

$$
\rho\mathbf u_{tt}=-\nabla p'.
$$

For small adiabatic compression, the fractional volume change is $\nabla\cdot\mathbf u$. Consequently,

$$
p'=-K\nabla\cdot\mathbf u.
$$

Combining the two equations,

$$
\rho\mathbf u_{tt}=K\nabla(\nabla\cdot\mathbf u).
$$

This is the acoustic displacement equation. Taking its divergence gives

$$
\rho\frac{\partial^2}{\partial t^2}(\nabla\cdot\mathbf u)
=K\nabla^2(\nabla\cdot\mathbf u).
$$

Since $p'=-K\nabla\cdot\mathbf u$ for constant $K$,

$$
\boxed{p'_{tt}=\frac{K}{\rho}\nabla^2p'.}
$$

Pressure therefore satisfies the standard scalar wave equation in a homogeneous, stationary, inviscid fluid. For the irrotational propagating acoustic displacement, $\nabla\times\mathbf u=0$, the vector identity

$$
\nabla(\nabla\cdot\mathbf u)
=\nabla^2\mathbf u+\nabla\times(\nabla\times\mathbf u)
$$

reduces the displacement equation to $\mathbf u_{tt}=c^2\nabla^2\mathbf u$ with $c^2=K/\rho$. The pressure equation is not a claim that all three unconstrained displacement polarisations propagate as sound; an inviscid fluid does not support bulk elastic shear waves.

---

# Part II — Multivariable Taylor expansion and another route to the wave equation

## 7. The multivariable chain rule from a parametrised path

### 7.1. Replace three independent coordinates by one path parameter

Consider a differentiable function

$$
f=f(x,y,z).
$$

Instead of changing $x,y,z$ independently, let all three coordinates depend on a single parameter $s$:

$$
x=x(s),
\qquad y=y(s),
\qquad z=z(s).
$$

Define

$$
g(s)=f(x(s),y(s),z(s)).
$$

Although $f$ is a function of three variables, $g$ is an ordinary function of a single variable. We can therefore study how the value of $f$ changes when we move along a path in three-dimensional space, using ordinary derivatives of $g$.

### 7.2. Derivation of the first chain rule

We need not assume a multivariable Taylor series to derive the chain rule.

Let a small change $\Delta s$ produce coordinate changes

$$
\Delta x=x(s+\Delta s)-x(s),
$$

and similarly $\Delta y,\Delta z$. The net change in $f$ can be split exactly into three successive changes, one coordinate at a time:

$$
\begin{aligned}
\Delta f={}&f(x+\Delta x,y+\Delta y,z+\Delta z)-f(x,y+\Delta y,z+\Delta z)\\
&+f(x,y+\Delta y,z+\Delta z)-f(x,y,z+\Delta z)\\
&+f(x,y,z+\Delta z)-f(x,y,z).
\end{aligned}
$$

By the one-variable mean value theorem applied to each difference,

$$
\Delta f=f_x(P_1)\Delta x+f_y(P_2)\Delta y+f_z(P_3)\Delta z,
$$

where each $P_i$ is some intermediate point on the corresponding short coordinate segment. Assume the first partial derivatives are continuous.

Divide by $\Delta s$:

$$
\frac{\Delta f}{\Delta s}
=f_x(P_1)\frac{\Delta x}{\Delta s}
+f_y(P_2)\frac{\Delta y}{\Delta s}
+f_z(P_3)\frac{\Delta z}{\Delta s}.
$$

As $\Delta s\to0$, all intermediate points approach $(x,y,z)$. We obtain

$$
\boxed{
\frac{dg}{ds}
=\frac{\partial f}{\partial x}\frac{dx}{ds}
+\frac{\partial f}{\partial y}\frac{dy}{ds}
+\frac{\partial f}{\partial z}\frac{dz}{ds}.
}
\tag{9}
$$

This explains the familiar total differential

$$
df=f_x\,dx+f_y\,dy+f_z\,dz.
$$

The differential is a linear map describing the first-order change of $f$, not an assertion that an arbitrary finite change has no higher-order contributions. Deriving the chain rule from the one-variable mean value theorem avoids relying on the very multivariable Taylor expansion that we intend to prove.

### 7.3. Repeated chain rule: the second derivative

Differentiate (9) once more, using the product rule:

$$
g''(s)
=\frac{df_x}{ds}x'+\frac{df_y}{ds}y'+\frac{df_z}{ds}z'
+f_x\,x''+f_y\,y''+f_z\,z''.
$$

For the first term, apply the same chain rule to the function $f_x(x,y,z)$:

$$
\frac{df_x}{ds}=f_{xx}x'+f_{xy}y'+f_{xz}z'.
$$

Likewise,

$$
\frac{df_y}{ds}=f_{yx}x'+f_{yy}y'+f_{yz}z',
$$

$$
\frac{df_z}{ds}=f_{zx}x'+f_{zy}y'+f_{zz}z'.
$$

Substituting and collecting terms, assuming continuous second derivatives so that mixed partials commute,

$$
\begin{aligned}
g''(s)={}&f_{xx}(x')^2+f_{yy}(y')^2+f_{zz}(z')^2\\
&+2f_{xy}x'y'+2f_{xz}x'z'+2f_{yz}y'z'\\
&+f_x\,x''+f_y\,y''+f_z\,z''.
\end{aligned}
\tag{10}
$$

Here $f_x\,x''$ means the product of the first partial derivative $f_x$ and the second path derivative $x''$.

Mixed derivatives are unavoidable in a general path because changing $y$ can change the $x$-derivative of $f$, and vice versa. The factors of two follow because each mixed combination appears in two orders, such as $f_{xy}x'y'$ and $f_{yx}y'x'$.

---

## 8. Multivariable Taylor expansion

### 8.1. Choose a straight path

Suppose we wish to expand $f$ from $P=(x_0,y_0,z_0)$ to

$$
Q=(x_0+h,y_0+k,z_0+l).
$$

Choose the straight path

$$
x(s)=x_0+sh,
\qquad
y(s)=y_0+sk,
\qquad
z(s)=z_0+sl.
$$

Then

$$
g(s)=f(x_0+sh,y_0+sk,z_0+sl).
$$

The parameter $s$ is dimensionless:

- $s=0$ corresponds to $P$;
- $s=1$ corresponds to $Q$.

We choose $s=1$ only because we built the desired displacement $(h,k,l)$ into the path itself. It is not an assumption that the distance is one metre. If we instead choose a unit direction $(n_x,n_y,n_z)$, the path can be written $(x,y,z)=(x_0,y_0,z_0)+s(n_x,n_y,n_z)$, where $s$ is an actual signed distance.

Along the first path,

$$
x'=h,\qquad y'=k,\qquad z'=l,
\qquad x''=y''=z''=0.
$$

### 8.2. Compute the Taylor coefficients

By the first chain rule,

$$
g'(0)=hf_x+kf_y+lf_z.
$$

By the second chain rule,

$$
\begin{aligned}
g''(0)={}&h^2f_{xx}+k^2f_{yy}+l^2f_{zz}\\
&+2hkf_{xy}+2hlf_{xz}+2klf_{yz}.
\end{aligned}
$$

All partial derivatives in these two equations are evaluated at $P$.

Apply the ordinary one-variable Taylor theorem to $g$ around zero, and evaluate at one:

$$
g(1)=g(0)+g'(0)+\frac{g''(0)}{2!}+R_2.
$$

Consequently,

$$
\begin{aligned}
f(x_0+h,y_0+k,z_0+l)
={}&f(x_0,y_0,z_0)\\
&+hf_x+kf_y+lf_z\\
&+\frac12\left(h^2f_{xx}+k^2f_{yy}+l^2f_{zz}\right)\\
&+hkf_{xy}+hlf_{xz}+klf_{yz}+R_2.
\end{aligned}
$$

If the third partial derivatives remain bounded near $P$, then

$$
R_2=O\left((h^2+k^2+l^2)^{3/2}\right).
$$

The Taylor theorem does not assume $g$ is a polynomial. A finite Taylor polynomial is an approximation with a controlled remainder. Exactly representing an arbitrary function by an infinite Taylor series requires additional analyticity assumptions.

### 8.3. Why mixed terms matter

Take the simple function

$$
f(x,y)=xy.
$$

Expanding directly,

$$
f(x+h,y+k)=(x+h)(y+k)=xy+hy+kx+hk.
$$

The first-order terms alone miss $hk$. Taylor's mixed term restores it, because $f_{xy}=1$.

In three dimensions, exactly the same reasoning gives all pairs of coordinate changes. A general multivariable expansion must contain mixed derivatives.

### 8.4. General order and compact operator notation

Repeated differentiation along the straight path is equivalent to applying the directional differential operator

$$
D=h\frac{\partial}{\partial x}
+k\frac{\partial}{\partial y}
+l\frac{\partial}{\partial z}.
$$

The coefficient of order $n$ is

$$
g^{(n)}(0)=D^nf(P).
$$

For sufficiently smooth $f$, the partial derivatives commute, so the multinomial theorem gives

$$
D^nf
=\sum_{a+b+d=n}
\frac{n!}{a!b!d!}
h^ak^bl^d
\frac{\partial^nf}{\partial x^a\partial y^b\partial z^d}.
$$

Therefore the Taylor expansion through order $N$ is

$$
f(P+\mathbf h)=
\sum_{a+b+d\le N}
\frac{h^ak^bl^d}{a!b!d!}
\frac{\partial^{a+b+d}f(P)}
{\partial x^a\partial y^b\partial z^d}
+R_N,
$$

where $\mathbf h=(h,k,l)$.

Only now introduce the gradient operator,

$$
\nabla=
\left(\frac{\partial}{\partial x},
\frac{\partial}{\partial y},
\frac{\partial}{\partial z}\right).
$$

Since $D=\mathbf h\cdot\nabla$, we can write

$$
f(P+\mathbf h)
=f(P)+(\mathbf h\cdot\nabla)f(P)
+\frac12(\mathbf h\cdot\nabla)^2f(P)+\cdots.
$$

Alternatively, with the Hessian matrix $H_f=(\partial_i\partial_jf)$,

$$
f(P+\mathbf h)
=f(P)+\mathbf h\cdot\nabla f(P)
+\frac12\mathbf h^T H_f(P)\mathbf h+R_2.
$$

The second-order directional derivative is generally **not** the Laplacian. The Laplacian is the trace of the Hessian:

$$
\nabla^2f=\operatorname{tr}(H_f)=f_{xx}+f_{yy}+f_{zz}.
$$

For a vector-valued function, the entire derivation applies component by component.

---

## 9. How Taylor expansions produce a three-dimensional wave equation

### 9.1. Start with a discrete physical model

Taylor's theorem alone cannot determine a dynamical equation. We still need a physical rule describing how neighbouring points interact.

Consider an ideal cubic lattice of equal masses separated by a distance $a$. Each lattice site has a scalar displacement $u(x,y,z,t)$, and is coupled to its six nearest neighbours through identical linear restoring interactions. Let $m$ be the mass at each site (kg) and $\kappa$ the coupling stiffness (N/m).

The force from the positive $x$ neighbour is

$$
F_{+x}=\kappa[u(x+a,y,z,t)-u(x,y,z,t)].
$$

The force from the negative $x$ neighbour is

$$
F_{-x}=\kappa[u(x-a,y,z,t)-u(x,y,z,t)].
$$

Their sum is

$$
F^{(x)}=\kappa[u(x+a,y,z,t)+u(x-a,y,z,t)-2u(x,y,z,t)].
$$

The $y$ and $z$ contributions have exactly the same structure. Newton's second law gives

$$
\begin{aligned}
m u_{tt}=\kappa\big[&
u(x+a,y,z,t)+u(x-a,y,z,t)\\
&+u(x,y+a,z,t)+u(x,y-a,z,t)\\
&+u(x,y,z+a,t)+u(x,y,z-a,t)\\
&-6u(x,y,z,t)\big].
\end{aligned}
\tag{11}
$$

This is a discrete scalar lattice model. It is not a claim that an arbitrary three-dimensional molecular solid has these scalar interactions.

### 9.2. Expand the neighbouring displacements

At a fixed time, use the Taylor expansion established in Section 8.

For the positive $x$ neighbour,

$$
u(x+a,y,z)
=u+au_x+\frac{a^2}{2}u_{xx}
+\frac{a^3}{6}u_{xxx}+O(a^4).
$$

For the negative $x$ neighbour,

$$
u(x-a,y,z)
=u-au_x+\frac{a^2}{2}u_{xx}
-\frac{a^3}{6}u_{xxx}+O(a^4).
$$

Adding and subtracting $2u$,

$$
\boxed{
u(x+a,y,z)+u(x-a,y,z)-2u(x,y,z)
=a^2u_{xx}+O(a^4).
}
$$

The first-order and third-order terms cancel due to the opposite directions of the shifts. The constant terms cancel because equal displacements of all sites produce no restoring force.

Repeating in the other directions,

$$
u(x,y+a,z)+u(x,y-a,z)-2u=a^2u_{yy}+O(a^4),
$$

$$
u(x,y,z+a)+u(x,y,z-a)-2u=a^2u_{zz}+O(a^4).
$$

Substitute into (11):

$$
m u_{tt}
=\kappa a^2(u_{xx}+u_{yy}+u_{zz})+O(\kappa a^4).
$$

Therefore,

$$
u_{tt}=\frac{\kappa a^2}{m}
\left(u_{xx}+u_{yy}+u_{zz}+O(a^2)\right).
$$

To take a continuum limit with finite mass density and stiffness, choose

$$
m=\rho a^3,
\qquad
\kappa=Ca.
$$

The latter scaling corresponds to a coupling whose force per face area is proportional to displacement difference divided by spacing. In particular,

$$
\frac{\kappa[u(x+a)-u(x)]}{a^2}
=C\frac{u(x+a)-u(x)}{a}\longrightarrow Cu_x.
$$

Thus this discrete model reproduces the scalar constitutive relation of Section 4. Its squared wave speed is

$$
\frac{\kappa a^2}{m}=
\frac{Ca\,a^2}{\rho a^3}=
\frac C\rho=c^2.
$$

Taking the smooth continuum limit,

$$
\boxed{
u_{tt}=c^2(u_{xx}+u_{yy}+u_{zz})
=c^2\nabla^2u.
}
$$

The Taylor-expansion method therefore leads to exactly the same continuum wave equation as the force-difference method.

### 9.3. Why do mixed derivatives disappear here?

The general Taylor expansion contains terms such as $hkf_{xy}$. In the cubic lattice, however, every nearest-neighbour displacement is along one coordinate axis. For an $x$ neighbour, the $y$ and $z$ increments are zero:

$$
(h,k,l)=(a,0,0)\quad\text{or}\quad(-a,0,0).
$$

All mixed products vanish. Adding the three pairs of axis neighbours gives the trace of the Hessian.

Another way to see the same geometric principle is to expand along an arbitrary unit direction $\mathbf n$, at distance $a$:

$$
f(P+a\mathbf n)+f(P-a\mathbf n)-2f(P)
=a^2\sum_{i,j}n_in_jf_{ij}(P)+O(a^4).
$$

Here mixed derivatives generally survive. But if we average uniformly over all directions on a sphere, symmetry gives

$$
\langle n_in_j\rangle=
\begin{cases}
1/3,&i=j,\\
0,&i\ne j.
\end{cases}
$$

The cross terms cancel because reflecting one coordinate changes their signs. The diagonal averages are equal and sum to one because $n_x^2+n_y^2+n_z^2=1$.

It follows that

$$
\boxed{
\left\langle f(P+a\mathbf n)\right\rangle
=f(P)+\frac{a^2}{6}\nabla^2f(P)+O(a^4).
}
$$

The Laplacian describes the leading-order difference between the value at a point and the average of the values surrounding it, when directions are treated equally.

The symmetry alone is a geometric identity. A wave equation follows only after specifying how that local difference produces acceleration.

### 9.4. Dispersion in the discrete model

The continuum limit is an approximation. To see what has been neglected, substitute a lattice plane wave

$$
u(\mathbf r,t)=Ue^{i(\mathbf k\cdot\mathbf r-\omega t)}
$$

into the exact discrete equation (11). Each shifted pair contributes $2\cos(k_ia)-2=-4\sin^2(k_ia/2)$, giving

$$
\boxed{
\omega^2=\frac{4\kappa}{m}
\left[
\sin^2\frac{k_xa}{2}
+\sin^2\frac{k_ya}{2}
+\sin^2\frac{k_za}{2}
\right].
}
$$

When $|k_i a|\ll1$, use $\sin(k_ia/2)\simeq k_ia/2$:

$$
\omega^2\simeq\frac{\kappa a^2}{m}(k_x^2+k_y^2+k_z^2)=c^2k^2.
$$

The wave equation is therefore the long-wavelength limit of this lattice model. At shorter wavelengths, the exact lattice dispersion is generally nonlinear and direction-dependent, reflecting its microscopic structure.

---

# Part III — Solutions and applications of the classical wave equation

## 10. Travelling waves and plane waves

### 10.1. One dimension: d'Alembert's solution

The wave equation in one dimension is $u_{tt}=c^2u_{xx}$. Introduce the characteristic variables

$$
\xi=x-ct,
\qquad
\eta=x+ct.
$$

By the chain rule,

$$
\partial_x=\partial_\xi+\partial_\eta,
\qquad
\partial_t=-c\partial_\xi+c\partial_\eta.
$$

Therefore,

$$
u_{tt}-c^2u_{xx}=-4c^2u_{\xi\eta}.
$$

The wave equation becomes $u_{\xi\eta}=0$. Integrating with respect to both independent variables,

$$
\boxed{u(x,t)=f(x-ct)+g(x+ct).}
$$

The first function retains its shape while moving in the positive $x$ direction, and the second moves in the negative direction. For an infinite uniform medium with initial displacement $u(x,0)=\phi(x)$ and velocity $u_t(x,0)=\chi(x)$, the corresponding solution is

$$
u(x,t)=\frac{\phi(x-ct)+\phi(x+ct)}2
+\frac{1}{2c}\int_{x-ct}^{x+ct}\chi(s)\,ds.
$$

Thus the second-order equation requires two initial conditions, rather than just an initial position.

### 10.2. Three dimensions: propagation in any direction

Let $\mathbf n$ be a constant unit vector and define

$$
q=n_xx+n_yy+n_zz-ct.
$$

Consider $u(x,y,z,t)=f(q)$. Surfaces of constant $q$ are planes normal to $\mathbf n$.

The chain rule gives

$$
u_{xx}=n_x^2 f''(q),
\quad
u_{yy}=n_y^2 f''(q),
\quad
u_{zz}=n_z^2 f''(q).
$$

Since $n_x^2+n_y^2+n_z^2=1$,

$$
\nabla^2u=f''(q).
$$

Meanwhile $u_{tt}=c^2f''(q)$. Hence any sufficiently smooth plane-wave profile $f(\mathbf n\cdot\mathbf r-ct)$ solves the homogeneous scalar wave equation.

For sinusoidal waves, use the complex representation

$$
u(\mathbf r,t)=Ue^{i(\mathbf k\cdot\mathbf r-\omega t)}.
$$

Substituting into the wave equation gives

$$
\boxed{\omega^2=c^2k^2.}
$$

The positive-frequency branch has $\omega=ck$, so its phase and group speeds are both $c$. This is why the ideal homogeneous classical wave equation does not disperse a one-dimensional travelling pulse.

### 10.3. Spherical waves

For a spherically symmetric field $u=u(r,t)$, where $r=\sqrt{x^2+y^2+z^2}$, the Cartesian Laplacian reduces, away from $r=0$, to

$$
\nabla^2u=\frac1{r^2}\frac{\partial}{\partial r}
\left(r^2\frac{\partial u}{\partial r}\right)
=u_{rr}+\frac{2}{r}u_r.
$$

Define $q(r,t)=ru(r,t)$. Because $q_{rr}=ru_{rr}+2u_r$ and $q_{tt}=ru_{tt}$, the radial wave equation becomes

$$
q_{tt}=c^2q_{rr}.
$$

Therefore,

$$
\boxed{u(r,t)=\frac{f(r-ct)+g(r+ct)}{r}.}
$$

For a purely outgoing spherical wave, the amplitude decreases as $1/r$ even in a lossless medium. Its far-field intensity decreases as $1/r^2$, corresponding to spreading over spherical surfaces of area $4\pi r^2$. The behaviour at the origin requires an appropriate source or regularity condition.

---

## 11. Standing waves, boundary conditions and eigenfunctions

Take a string of length $L$ with fixed ends:

$$
u(0,t)=u(L,t)=0.
$$

Seek a separated solution $u(x,t)=X(x)Q(t)$. Substitution yields

$$
XQ''=c^2X''Q.
$$

Dividing by $c^2XQ$ where nonzero,

$$
\frac{Q''}{c^2Q}=\frac{X''}{X}=-k^2.
$$

The left side depends only on time and the right side only on position, so both equal a constant. The spatial and temporal ODEs are

$$
X''+k^2X=0,
\qquad
Q''+c^2k^2Q=0.
$$

For nontrivial fixed-end solutions,

$$
X(x)=A\sin(kx),
\qquad
\sin(kL)=0.
$$

Thus

$$
k_n=\frac{n\pi}{L},
\qquad n=1,2,3,\ldots,
$$

and

$$
\boxed{\omega_n=ck_n=\frac{n\pi c}{L}.}
$$

The general modal solution, for suitable initial data, is

$$
u(x,t)=\sum_{n=1}^\infty
\left(A_n\cos\omega_nt+B_n\sin\omega_nt\right)
\sin\frac{n\pi x}{L}.
$$

The constants $A_n$ and $B_n$ are determined by the initial displacement and velocity through Fourier sine series. For example, if $u(x,0)=\phi(x)$ and $u_t(x,0)=\chi(x)$,

$$
A_n=\frac2L\int_0^L\phi(x)\sin\frac{n\pi x}{L}\,dx,
$$

$$
B_n=\frac{2}{L\omega_n}\int_0^L\chi(x)\sin\frac{n\pi x}{L}\,dx.
$$

The spatial problem is a Sturm–Liouville eigenvalue problem:

$$
-X''=k^2X,
\qquad X(0)=X(L)=0.
$$

Its eigenfunctions are orthogonal. This connects wave equations directly to the eigenfunction methods used for differential equations: solving a PDE can be reduced to finding the spatial eigenfunctions and their individual time evolution.

In three dimensions, the analogous problem is $-\nabla^2X=k^2X$ with suitable boundary conditions. Examples include acoustic cavity resonances, vibrating membranes, electromagnetic cavities (with appropriate vector field boundary conditions) and spatial modes of quantum systems.

---

## 12. The Helmholtz equation and scattering

A monochromatic field can be written as

$$
u(\mathbf r,t)=\operatorname{Re}[U(\mathbf r)e^{-i\omega t}].
$$

The second time derivative gives $-\omega^2Ue^{-i\omega t}$. Substituting into the classical wave equation,

$$
-\omega^2U=c^2\nabla^2U.
$$

Hence,

$$
\boxed{(\nabla^2+k^2)U=0,\qquad k=\omega/c.}
$$

This is the Helmholtz equation. It is the frequency-domain representation of the homogeneous classical wave equation.

An inhomogeneous medium may instead obey the scalar force-balance equation from Section 4,

$$
\nabla\cdot(C(\mathbf r)\nabla u)=\rho(\mathbf r)u_{tt}.
$$

Its time-harmonic form is

$$
\boxed{
\nabla\cdot(C(\mathbf r)\nabla U)+\omega^2\rho(\mathbf r)U=0.
}
$$

The spatial variation of stiffness cannot generally be taken outside the derivative. For a regular field with no singular surface force, the natural interface conditions in this scalar mechanical model are continuity of displacement (for perfect bonding) and continuity of normal transmitted traction $C\partial U/\partial n$.

Spatial variations of constitutive parameters redirect and scatter waves. This is why Helmholtz-type equations are fundamental in acoustic scattering, photonics and disordered-media modelling. The precise coefficients and interface conditions depend on the physics; full electromagnetic scattering generally requires the Maxwell vector equations rather than a scalar approximation.

---

## 13. Energy transport

For a homogeneous scalar medium satisfying

$$
\rho u_{tt}=C\nabla^2u,
$$

multiply by $u_t$:

$$
\rho u_{tt}u_t=C u_t\nabla^2u.
$$

Use the product-rule identity

$$
u_t\nabla^2u=\nabla\cdot(u_t\nabla u)
-\nabla u_t\cdot\nabla u.
$$

Because

$$
\rho u_{tt}u_t=\frac{\partial}{\partial t}
\left(\frac12\rho u_t^2\right),
$$

and

$$
C\nabla u_t\cdot\nabla u=\frac{\partial}{\partial t}
\left(\frac12C|\nabla u|^2\right),
$$

we obtain

$$
\frac{\partial}{\partial t}
\left(\frac12\rho u_t^2+\frac12C|\nabla u|^2\right)
+\nabla\cdot(-Cu_t\nabla u)=0.
$$

Define the energy density and energy flux,

$$
e=\frac12\rho u_t^2+\frac12C|\nabla u|^2,
\qquad
\mathbf J_E=-Cu_t\nabla u.
$$

Then

$$
\boxed{\frac{\partial e}{\partial t}+\nabla\cdot\mathbf J_E=0.}
$$

The two terms in $e$ are kinetic and elastic energy per unit volume (J/m³); $\mathbf J_E$ has units W/m². Integrating over a fixed region and applying the divergence theorem shows that energy changes inside it only through flux across the boundary. Waves can transport energy even when material points simply oscillate about equilibrium.

---

# Part IV — Wave equations in other physical theories

## 14. Electromagnetic waves from Maxwell's equations

Unlike mechanical waves, electromagnetic waves need no material medium. Their dynamics follow from coupled electric and magnetic fields, not from Newton's second law applied to a material element.

### 14.1. Maxwell's equations in vacuum

In a source-free region, with no free charges or currents,

$$
\nabla\cdot\mathbf E=0,
\qquad
\nabla\cdot\mathbf B=0,
$$

$$
\nabla\times\mathbf E=-\frac{\partial\mathbf B}{\partial t},
$$

$$
\nabla\times\mathbf B=\mu_0\epsilon_0
\frac{\partial\mathbf E}{\partial t}.
$$

Here $\mathbf E$ is the electric field (V/m), $\mathbf B$ the magnetic flux density (T), $\epsilon_0$ the vacuum permittivity (F/m), and $\mu_0$ the vacuum permeability (H/m).

Faraday's law couples the spatial curl of the electric field to the time derivative of the magnetic field. The Ampère–Maxwell law supplies the reverse coupling.

### 14.2. Deriving the electric-field wave equation

Take the curl of Faraday's law:

$$
\nabla\times(\nabla\times\mathbf E)
=-\frac{\partial}{\partial t}(\nabla\times\mathbf B).
$$

Substitute the Ampère–Maxwell law:

$$
\nabla\times(\nabla\times\mathbf E)
=-\mu_0\epsilon_0\frac{\partial^2\mathbf E}{\partial t^2}.
$$

Use the Cartesian vector identity

$$
\nabla\times(\nabla\times\mathbf E)
=\nabla(\nabla\cdot\mathbf E)-\nabla^2\mathbf E.
$$

The source-free Gauss law gives $\nabla\cdot\mathbf E=0$. Therefore,

$$
-\nabla^2\mathbf E
=-\mu_0\epsilon_0\mathbf E_{tt}.
$$

Thus

$$
\boxed{\nabla^2\mathbf E=\mu_0\epsilon_0\mathbf E_{tt}.}
$$

### 14.3. Deriving the magnetic-field wave equation

Take the curl of the Ampère–Maxwell law:

$$
\nabla\times(\nabla\times\mathbf B)
=\mu_0\epsilon_0\frac{\partial}{\partial t}(\nabla\times\mathbf E).
$$

Substitute Faraday's law:

$$
\nabla\times(\nabla\times\mathbf B)
=-\mu_0\epsilon_0\mathbf B_{tt}.
$$

Since $\nabla\cdot\mathbf B=0$, the same identity gives

$$
\boxed{\nabla^2\mathbf B=\mu_0\epsilon_0\mathbf B_{tt}.}
$$

Both fields satisfy the vector wave equation, with the vacuum speed of light

$$
\boxed{c_0=\frac1{\sqrt{\mu_0\epsilon_0}}.}
$$

The two fields are not independent arbitrary vector waves; solutions must also satisfy Maxwell's divergence and curl equations.

### 14.4. Plane-wave polarisation

For a plane wave $\mathbf E=\mathbf E_0e^{i(\mathbf k\cdot\mathbf r-\omega t)}$, Gauss's law becomes

$$
i\mathbf k\cdot\mathbf E_0=0.
$$

Hence $\mathbf E_0$ is perpendicular to the propagation direction. Faraday's law gives

$$
i\mathbf k\times\mathbf E_0=i\omega\mathbf B_0,
$$

so

$$
\boxed{\mathbf B_0=\frac1\omega\mathbf k\times\mathbf E_0.}
$$

Consequently, $\mathbf k$, $\mathbf E_0$ and $\mathbf B_0$ are mutually perpendicular for an ordinary vacuum plane wave, with $|\mathbf B_0|=|\mathbf E_0|/c_0$ for linear polarisation (and the corresponding vector relation for general polarisation).

In a homogeneous, linear, isotropic, nondispersive, source-free dielectric of constant permittivity $\epsilon$ and permeability $\mu_{\mathrm{em}}$, the same argument yields $c=1/\sqrt{\epsilon\mu_{\mathrm{em}}}$. For an inhomogeneous medium one must retain the spatially varying coefficients in Maxwell's equations; the scalar wave equation is not automatically sufficient.

The electromagnetic energy flux is the Poynting vector

$$
\mathbf S_{\mathrm{em}}=\frac1{\mu_0}\mathbf E\times\mathbf B
$$

in vacuum. Like the mechanical energy flux, it describes energy transport through space, but it arises from electromagnetic field energy.

---

## 15. The Schrödinger equation: a different kind of wave equation

### 15.1. Physical motivation from matter waves

Quantum mechanics describes a nonrelativistic particle by a complex wavefunction $\psi(\mathbf r,t)$, whose squared modulus is a position probability density for a normalised single-particle state.

The Schrödinger equation is a fundamental dynamical postulate of nonrelativistic quantum mechanics. It cannot be deduced from Newton's law or the classical wave equation alone. Nevertheless, we can motivate its free-particle form from the Planck and de Broglie relations.

Consider a free-particle plane wave

$$
\psi=Ae^{i(\mathbf k\cdot\mathbf r-\omega t)}.
$$

Quantum mechanically,

$$
E=\hbar\omega,
\qquad
\mathbf p=\hbar\mathbf k,
$$

where $E$ is energy (J), $\mathbf p$ momentum (kg m/s), and $\hbar$ the reduced Planck constant (J s).

For a nonrelativistic free particle of mass $m$,

$$
E=\frac{p^2}{2m}.
$$

Hence

$$
\hbar\omega=\frac{\hbar^2 k^2}{2m}.
$$

Differentiate the plane wave with respect to time:

$$
\frac{\partial\psi}{\partial t}=-i\omega\psi,
$$

so

$$
i\hbar\frac{\partial\psi}{\partial t}=E\psi.
$$

Similarly,

$$
\nabla^2\psi=-k^2\psi,
$$

giving

$$
-\frac{\hbar^2}{2m}\nabla^2\psi
=\frac{p^2}{2m}\psi.
$$

Comparing the two expressions motivates

$$
\boxed{
i\hbar\frac{\partial\psi}{\partial t}
=-\frac{\hbar^2}{2m}\nabla^2\psi.
}
$$

By linearity, this equation also evolves superpositions of such free plane waves. The plane waves themselves are idealised, not square-integrable states in infinite space; localised states can be formed by superposing them in wave packets.

### 15.2. Including a potential

In a conservative nonrelativistic system with scalar potential energy $V(\mathbf r,t)$ (J), the classical energy function is

$$
H=\frac{p^2}{2m}+V.
$$

The quantum correspondence prescription for a particle without a magnetic vector potential is

$$
E\longrightarrow i\hbar\partial_t,
\qquad
\mathbf p\longrightarrow -i\hbar\nabla.
$$

The Hamiltonian operator is then

$$
\hat H=-\frac{\hbar^2}{2m}\nabla^2+V.
$$

The time-dependent Schrödinger equation is

$$
\boxed{
i\hbar\frac{\partial\psi}{\partial t}
=\hat H\psi
=\left(-\frac{\hbar^2}{2m}\nabla^2+V\right)\psi.
}
$$

This operator correspondence motivates the usual Hamiltonian, rather than proving quantum mechanics from classical mechanics.

### 15.3. Energy eigenfunctions and time-independent Schrödinger equation

If $V$ is independent of time, seek a separable solution

$$
\psi(\mathbf r,t)=\phi(\mathbf r)Q(t).
$$

Substitution gives

$$
i\hbar\frac{Q'}Q
=\frac{\hat H\phi}{\phi}.
$$

The left side depends only on time and the right side only on position. Both must equal a separation constant $E$.

Thus

$$
Q(t)=e^{-iEt/\hbar},
$$

and

$$
\boxed{
\hat H\phi=E\phi,
\qquad
-\frac{\hbar^2}{2m}\nabla^2\phi+V\phi=E\phi.
}
$$

In a constant potential region,

$$
\nabla^2\phi+\frac{2m(E-V)}{\hbar^2}\phi=0.
$$

When $E>V$, this is mathematically a Helmholtz equation with $k^2=2m(E-V)/\hbar^2$. When $E<V$, the sign changes and exponential spatial behaviour becomes possible; this is central to quantum tunnelling.

For a one-dimensional infinite square well of width $L$, the boundary conditions are $\phi(0)=\phi(L)=0$. As with the fixed-end string, the spatial eigenfunctions are

$$
\phi_n(x)=\sqrt{\frac2L}\sin\frac{n\pi x}{L}.
$$

But the energy eigenvalues are

$$
E_n=\frac{\hbar^2\pi^2n^2}{2mL^2},
$$

rather than the string's frequencies $\omega_n=n\pi c/L$. Similar eigenfunctions do not imply identical physical dynamics.

### 15.4. The essential difference: dispersion and time evolution

For a free particle,

$$
\boxed{\omega=\frac{\hbar k^2}{2m}.}
$$

The phase speed and group speed (for $k>0$) are

$$
v_{\mathrm{ph}}=\frac{\omega}{k}=\frac{\hbar k}{2m},
\qquad
v_g=\frac{d\omega}{dk}=\frac{\hbar k}{m}=\frac pm.
$$

Different wave numbers have different group speeds, so a free quantum wave packet can spread. In contrast, the ideal classical wave equation has the linear dispersion relation $\omega=ck$.

The Schrödinger equation is also first order in time, so a complete initial wavefunction is sufficient to specify its subsequent unitary evolution (for an appropriate self-adjoint Hamiltonian). The classical wave equation is second order in time and generally requires both initial displacement and initial velocity.

### 15.5. Probability conservation and the role of self-adjointness

For a real potential, let $P=|\psi|^2$. Taking the complex conjugate of the Schrödinger equation and combining the two equations,

$$
\begin{aligned}
\frac{\partial P}{\partial t}
&=\psi^*\psi_t+\psi\psi_t^*\\
&=\frac{i\hbar}{2m}
(\psi^*\nabla^2\psi-\psi\nabla^2\psi^*).
\end{aligned}
$$

The potential contributions cancel. Apply the product rule,

$$
\psi^*\nabla^2\psi-\psi\nabla^2\psi^*
=\nabla\cdot(\psi^*\nabla\psi-\psi\nabla\psi^*).
$$

Define the probability current density

$$
\mathbf j=\frac{\hbar}{2mi}
(\psi^*\nabla\psi-\psi\nabla\psi^*).
$$

Then

$$
\boxed{\frac{\partial P}{\partial t}+\nabla\cdot\mathbf j=0.}
$$

This is a local conservation law, analogous in mathematical form to the energy conservation law in Section 13. Its conserved quantity is probability, not the energy density of a vibrating mechanical medium. With appropriate boundary conditions ensuring a self-adjoint Hamiltonian and no net probability flux out of the full system, total probability is conserved.

---

# Part V — A wider perspective

## 16. Related equations and limits of the standard wave equation

The wave equation is one member of a larger family of field equations. Its form changes when we change the physical laws or approximations.

| System | Representative equation | Physical character |
|---|---|---|
| Uniform classical scalar wave | $u_{tt}=c^2\nabla^2u$ | Propagation at constant speed |
| Inhomogeneous scalar mechanical medium | $\rho u_{tt}=\nabla\cdot(C\nabla u)$ | Spatially varying material properties and scattering |
| Damped, driven wave | $u_{tt}+2\gamma u_t=c^2\nabla^2u+f$ | Energy loss and external forcing |
| Isotropic elastic solid | $\rho\mathbf u_{tt}=G\nabla^2\mathbf u+(\lambda+G)\nabla(\nabla\cdot\mathbf u)$ | Coupled compression and shear |
| Source-free vacuum electromagnetism | $\mathbf E_{tt}=c_0^2\nabla^2\mathbf E$, with Maxwell constraints | Transverse electromagnetic propagation |
| Free Schrödinger equation | $i\hbar\psi_t=-\hbar^2\nabla^2\psi/(2m)$ | Quantum probability amplitude, dispersive |
| Diffusion equation | $q_t=D\nabla^2q$ | Relaxation and spreading, rather than ideal wave propagation |

Here $\gamma$ is a damping rate (s⁻¹), $f$ is a prescribed driving acceleration for a displacement equation (m/s²), and $D$ is a diffusivity (m²/s).

Two useful contrasts:

- **Anisotropy.** A scalar constitutive relation $S_i=\sum_jC_{ij}u_{x_j}$ gives $\rho u_{tt}=\sum_{i,j}\partial_i(C_{ij}\partial_j u)$. Off-diagonal stiffnesses may produce mixed spatial derivatives. Different propagation directions can have different wave speeds.
- **Nonlinearity.** If a one-dimensional internal force is $F=F(u_x)$ rather than simply proportional to $u_x$, the exact local balance in that model is $\mu u_{tt}=\partial_xF(u_x)$. Applying the chain rule gives $\mu u_{tt}=F'(u_x)u_{xx}$. The coefficient can depend on the evolving strain, so the standard linear superposition principle no longer applies.

Thus, a Laplacian in an equation is not by itself enough to identify the physical process. The time derivative, constitutive law, field variables, coefficients and boundary conditions all matter.

---

## 17. Final summary

The physical route begins with the elementary force balance:

$$
\Delta F=m_{\mathrm{el}}a.
$$

In one dimension, this becomes

$$
\frac{\partial F}{\partial x}\Delta x
=m_{\mathrm{el}}\frac{\partial^2u}{\partial t^2}
\quad\text{(leading order).}
$$

Dividing by the element size produces $F_x=\mu u_{tt}$. In three dimensions the analogous force description is traction, i.e. force per unit area. For a scalar displacement,

$$
\nabla\cdot\mathbf S=\rho u_{tt},
$$

and for a vector displacement,

$$
\nabla\cdot\boldsymbol\sigma=\rho\mathbf u_{tt}.
$$

These are dynamical balance laws. A constitutive law supplies the physical link between internal force and deformation.

The mathematical route begins with a parametrised path,

$$
g(s)=f(x_0+sh,y_0+sk,z_0+sl),
$$

and repeatedly applies the chain rule before using ordinary one-variable Taylor's theorem. Symmetric nearest-neighbour differences cancel the constant and odd terms and retain the second spatial derivatives. For equivalent couplings along the three coordinate axes, these derivatives sum to the Laplacian. Newton's second law then supplies the second time derivative.

Under the assumptions of the homogeneous isotropic scalar model, both routes yield

$$
\boxed{\nabla^2u=\frac1{c^2}u_{tt}.}
$$

The broader lesson is to identify the underlying dynamical and constitutive laws first, rather than assuming every disturbance must satisfy this equation. Mechanical, electromagnetic and quantum waves share mathematical structures, but they arise from different physical principles.

---

## References and further reading

The following are recommended sources for the mathematical and physical material. The derivations above have been arranged in the force-difference and parametrised-path order developed in discussion, with additional explanations and applications.

1. Matthew J. Hancock, [The 1-D Wave Equation](https://ocw.mit.edu/courses/18-303-linear-partial-differential-equations-fall-2006/resources/waveeqni/), MIT OpenCourseWare, 18.303 Linear Partial Differential Equations. Physical derivation of the string equation and normal modes (Sections 1–2 and 11 of these notes).
2. MIT OpenCourseWare, [Physics III: Vibrations and Waves — Lecture 9: Wave Equation, Standing Waves, Fourier Series](https://ocw.mit.edu/courses/8-03sc-physics-iii-vibrations-and-waves-fall-2016/pages/part-i-mechanical-vibrations-and-waves/lecture-9/). The discrete-to-continuum limit, normal modes and Fourier decomposition (Sections 9–11).
3. OpenStax, *University Physics, Volume 1*, [12.3 Stress, Strain, and Elastic Modulus](https://openstax.org/books/university-physics-volume-1/pages/12-3-stress-strain-and-elastic-modulus), [16.3 Wave Speed on a Stretched String](https://openstax.org/books/university-physics-volume-1/pages/16-3-wave-speed-on-a-stretched-string), and [17.2 Speed of Sound](https://openstax.org/books/university-physics-volume-1/pages/17-2-speed-of-sound). Mechanical restoring forces, wave speeds and bulk modulus (Sections 2–3 and 6.3).
4. Johns Hopkins University, [Taylor's Formula in Several Variables, Lecture 9](https://math.jhu.edu/~lindblad/211/l9.pdf). Reduction of a multivariable Taylor expansion to a one-variable expansion along a straight path (Sections 7–8).
5. Technische Universität München, [Wave Equations of Linear Acoustics and Elastodynamics, §2.1](https://mediatum.ub.tum.de/doc/1650004/document.pdf#page=21). Navier–Lamé equations and longitudinal and transverse wave speeds (Section 6).
6. MIT OpenCourseWare, [Calculus with Theory — 29.4 The Wave Equation](https://ocw.mit.edu/ans7870/18/18.013a/textbook/HTML/chapter29/section04.html), and OpenStax, *University Physics, Volume 2*, [Chapter 16 Key Equations](https://openstax.org/books/university-physics-volume-2/pages/16-key-equations). Source-free Maxwell equations and electromagnetic waves (Section 14).
7. MIT OpenCourseWare, [8.04 Quantum Physics I — Lecture Notes](https://ocw.mit.edu/courses/8-04-quantum-physics-i-spring-2016/pages/lecture-notes/), especially Lectures 4–7. Matter waves, phase and group velocities, the Schrödinger equation, probability current and wave packets (Section 15).
8. MIT OpenCourseWare, [Introduction to Oscillations and Waves — Lecture Notes](https://ocw.mit.edu/courses/res-8-009-introduction-to-oscillations-and-waves-summer-2017/pages/lecture-notes/), especially Lectures 7–9. Wave propagation, boundaries, standing waves and electromagnetic waves.



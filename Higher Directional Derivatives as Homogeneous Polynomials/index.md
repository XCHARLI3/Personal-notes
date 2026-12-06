# Higher Directional Derivatives as Homogeneous Polynomials

Suppose we know how a surface bends along the $x$ and $y$ axes at a point. Can we tell how it bends along a diagonal? Consider $F(x,y)=xy$ at the origin. Along either axis the function stays zero. Along the line $(x,y)=(t,t)$, its value is $t^2$, with second derivative $2$. The two axis measurements have missed something. To see what it is, let the direction vary.

## 1. The second derivative along a line

### 1.1 Change one input at a time

Think of $F(x,y)$ as the height above the point $(x,y)$. If we hold $y$ fixed, height is a function of $x$ alone. Its ordinary derivative is called the **partial derivative with respect to $x$**. We write it as $F_x$ or $\partial_x F$. At a point $p=(x_0,y_0)$,

$$
F_x(p)=\lim_{h\to0}\frac{F(x_0+h,y_0)-F(x_0,y_0)}{h}.
$$

Holding $x$ fixed instead gives $F_y$. For $F(x,y)=xy$, treating $y$ as a constant gives $F_x=y$. Treating $x$ as a constant gives $F_y=x$.

The slope $F_x$ is itself a function of position, so we can ask how it changes. Write $F_{xx}$ for its derivative with respect to $x$, and $F_{xy}$ for its derivative with respect to $y$. In our example $F_x=y$, so $F_{xx}=0$ and $F_{xy}=1$. The latter number has a simple meaning: if you move up one unit in $y$, the slope you would measure in the $x$ direction increases by one. We call $F_{xy}$ a **mixed partial derivative** because it involves both inputs.

### 1.2 Change both inputs along a straight line

Start at $p$ and let $t$ play the role of time. If the horizontal and vertical coordinates change at constant rates $a$ and $b$, then

$$
x(t)=x_0+at,\qquad y(t)=y_0+bt.
$$

Write $v=(a,b)$ for the velocity and $p+tv$ for the point reached at time $t$. The height along the path is an ordinary one-variable function $g(t)=F(p+tv)$. We allow any speed, so $(1,1)$ means that both coordinates increase by one per unit time.

How do we compute $g'(t)$ from the two partial derivatives? Write $(x,y)$ for the current point. In a short time $h$, the displacements are $ah$ and $bh$. Split the change in height into two steps:

$$
\begin{aligned}
g(t+h)-g(t)
={}&[F(x+ah,y+bh)-F(x,y+bh)]\\
 &+[F(x,y+bh)-F(x,y)].
\end{aligned}
$$

Each bracket changes just one input. Divide by $h$. For the first bracket, divide by its horizontal displacement $ah$ and multiply by $a$. The one-variable mean value theorem says that this quotient of height change by horizontal displacement equals $F_x$ somewhere on that short horizontal segment. As $h$ tends to zero, the whole segment shrinks to $(x,y)$. Assuming continuous partial derivatives, the first bracket divided by $h$ therefore tends to $aF_x(x,y)$. The vertical step gives $bF_y(x,y)$ in the same way. If either displacement is zero, its bracket vanishes directly. Adding the limits gives

$$
g'(t)=aF_x(p+tv)+bF_y(p+tv).
$$

An **operator** is a rule that takes a function and returns another function. Here the rule is $D_v F=aF_x+bF_y$, written more briefly as $D_v=a\partial_x+b\partial_y$. Evaluating the result at $p$ gives the derivative along our line at $t=0$.

### 1.3 Apply the same rule a second time

In $g'(t)$, the numbers $a,b$ are constant. Only the values of $F_x$ and $F_y$ change as we move. Applying the rule from Section 1.2 to each of these two functions gives

$$
\begin{aligned}
D_v(F_x)&=aF_{xx}+bF_{xy},\\
D_v(F_y)&=aF_{yx}+bF_{yy}.
\end{aligned}
$$

Multiply the first line by $a$ and the second by $b$, just as in $g'=aF_x+bF_y$. At $t=0$ all four derivatives are evaluated at $p$. We assume from here on that $F$ is smooth (its derivatives of every order exist and are continuous). Under this assumption, taking one $x$ derivative and one $y$ derivative gives the same value in either order. Consequently,

$$
\begin{aligned}
g''(0)
&=a(aF_{xx}+bF_{xy})+b(aF_{yx}+bF_{yy})\\
&=a^2F_{xx}+2abF_{xy}+b^2F_{yy}.
\end{aligned}
$$

The two cross terms agree because $F_{xy}=F_{yx}$. Once $p$ is fixed, the three second derivatives are numbers. The expression is therefore a **quadratic form in $a,b$**. For the opening example, $F_{xx}=F_{yy}=0$ and $F_{xy}=1$, so the whole quadratic form is $2ab$. Its value is zero on either axis and equals $2$ at $(a,b)=(1,1)$.

## 2. What changes at order $n$?

Each time we differentiate along the line, we apply $D_v$ once more. Thus the $n$th derivative at $t=0$ is

$$
g^{(n)}(0)=D_v^n F(p)=(a\partial_x+b\partial_y)^n F(p).
$$

Here the power means repeated application: $D_v^2F=D_v(D_vF)$. This works at every order because the identity for $g'(t)$ holds at every point along the line. For example, at order three, the term with two $x$ derivatives and one $y$ derivative can arise in three orders: $xxy$, $xyx$ and $yxx$. Each contributes $a^2b$ times the same mixed derivative. The coefficient of that derivative is therefore $3a^2b$.

Think of the last power as $n$ factors. In each factor we choose either $a\partial_x$ or $b\partial_y$. Suppose we choose the first option $k$ times. The resulting term contains

- $k$ factors of $a$ and $k$ derivatives with respect to $x$,
- $n-k$ factors of $b$ and $n-k$ derivatives with respect to $y$.

The number of choices is $\binom nk=n!/[k!(n-k)!]$. To see the count, select the $k$ positions one at a time: there are $n(n-1)\cdots(n-k+1)$ ordered selections. Each set of positions is counted $k!$ times, once per ordering. Dividing leaves $\binom nk$ ways to choose the $k$ positions. Because $a,b$ are constant and the partial derivatives commute, every one of those choices gives the same term. Adding them gives

$$
\boxed{
D_v^n F(p)=
\sum_{k=0}^{n}\binom{n}{k}
a^k b^{n-k}
\bigl(\partial_x^k\partial_y^{n-k}F\bigr)(p).
}
$$

Each term has total degree $k+(n-k)=n$ in $a,b$. This is what **homogeneous of degree $n$** means here. Indeed, $(\lambda a)^k(\lambda b)^{n-k}=\lambda^n a^k b^{n-k}$. Thus $D_{\lambda v}^nF(p)=\lambda^nD_v^nF(p)$. The function $F$ itself can have any shape. The polynomial describes how its $n$th derivative at one point depends on the vector we choose.

## 3. Reading the formula backwards

Can we recover a mixed derivative by taking derivatives along lines? At second order, take the two axis vectors and the diagonal vector. At the same point $p$ the quadratic form gives

$$
\begin{aligned}
D_{(1,0)}^2 F &= F_{xx},\\
D_{(0,1)}^2 F &= F_{yy},\\
D_{(1,1)}^2 F &= F_{xx}+2F_{xy}+F_{yy}.
\end{aligned}
$$

Subtract the first two readings from the third and divide by two:

$$
F_{xy}=\tfrac12\bigl(D_{(1,1)}^2 F-D_{(1,0)}^2 F-D_{(0,1)}^2 F\bigr).
$$

The same idea works at higher orders. Set $v=(1,s)$, where $s$ is the slope of the line. The formula in Section 2 becomes a polynomial in one variable,

$$
q(s)=D_{(1,s)}^nF(p)
=\sum_{j=0}^{n}\binom{n}{j}
\bigl(\partial_x^{n-j}\partial_y^j F\bigr)(p)\,s^j.
$$

Here $j$ counts the $y$ derivatives. For example, with $n=2$ this reads $q(s)=F_{xx}+2sF_{xy}+s^2F_{yy}$. Reading the linear coefficient and dividing by two recovers $F_{xy}$. At order $n$, the same reasoning applies to each power of $s$.

Each coefficient gives one partial derivative after division by its binomial factor. To determine all the coefficients, it suffices to know $q$ at $n+1$ distinct slopes. Indeed, if two polynomials of degree at most $n$ agree at all those slopes, their difference has $n+1$ roots and must vanish identically.

## 4. An application to Rodrigues’ formula

First take $F(x,y)=f(x)g(y)$ and follow the diagonal $(x,y)=(z,z)$. Along it, $F$ is the ordinary product $f(z)g(z)$. Each $x$ derivative acts only on $f$, and each $y$ derivative acts only on $g$. Putting $a=b=1$ in Section 2 therefore gives the Leibniz rule,

$$
\frac{d^n}{dz^n}[f(z)g(z)]
=\sum_{k=0}^n\binom{n}{k} f^{(k)}(z)g^{(n-k)}(z).
$$

### 4.1 Which function are we trying to find?

Imagine a temperature pattern on a sphere that is unchanged by rotation around the polar axis. Its angular dependence can be described by a single variable $z=\cos\theta$, where $\theta$ is the angle measured from the north pole. Thus $z=1$ at the north pole and $z=-1$ at the south pole. Legendre polynomials provide building blocks for such angular patterns. For each nonnegative integer $m$, we want a polynomial $P_m$ satisfying Legendre’s equation

$$
(1-z^2)P_m''-2zP_m'+m(m+1)P_m=0.
$$

A polynomial stays finite at both poles. Also, multiplying a solution by a constant gives another solution, since every term in the equation is linear in $P_m$ or its derivatives. We fix the scale by requiring $P_m(1)=1$. Rodrigues’ formula gives a way to construct this polynomial for any $m$ using just one-variable differentiation.

### 4.2 Why differentiate a product $m+1$ times?

Try $u=(z^2-1)^m$ for $m\geq1$, and take $y=u^{(m)}$ as a candidate. The superscript in parentheses denotes the number of derivatives. Since $u$ has degree $2m$, our candidate has degree $m$, as desired. To check the equation, we need a relation between $y$, $y'$ and $y''$. The factor $z^2-1$ makes it easy to start with a relation involving $u$ and $u'$: differentiating by the chain rule and then multiplying both sides by $z^2-1$ gives

$$
u'=2mz(z^2-1)^{m-1},
\qquad
(z^2-1)u'=2mzu.
$$

Now $y'=u^{(m+1)}$ and $y''=u^{(m+2)}$. The highest derivative we start with is $u'$. To reach $u^{(m+2)}$ we need $m+1$ more derivatives. Apply them to both sides of the identity. On the left, the first factor $z^2-1$ can take zero, one or two derivatives. Its successive derivatives are $2z$, then $2$, then zero. If $k$ derivatives land on $z^2-1$, the remaining $m+1-k$ land on $u'$, giving $u^{(m+2-k)}$. For $k=0,1,2$, the numbers of choices are $1$, $m+1$ and $m(m+1)/2$. The product rule therefore gives

$$
\begin{aligned}
\frac{d^{m+1}}{dz^{m+1}}[(z^2-1)u']
={}&(z^2-1)u^{(m+2)}\\
&+(m+1)\,2z\,u^{(m+1)}\\
&+\binom{m+1}{2}\,2\,u^{(m)}.
\end{aligned}
$$

On the right, $z$ can take at most one derivative, leaving just two terms:

$$
\frac{d^{m+1}}{dz^{m+1}}[2mzu]
=2mz\,u^{(m+1)}+2m(m+1)u^{(m)}.
$$

Equate the two sides. Moving the terms to the left leaves $2z$ as the coefficient of $u^{(m+1)}$, and $m(m+1)-2m(m+1)=-m(m+1)$ as the coefficient of $u^{(m)}$. Substitute $y=u^{(m)}$ and multiply by $-1$:

$$
(1-z^2)y''-2zy'+m(m+1)y=0.
$$

### 4.3 Fix the scale at the north pole

Our candidate now satisfies exactly the equation in Section 4.1. Why is the scale the only choice left? If a nonzero polynomial solution has leading term $cz^d$, the coefficient of $z^d$ in the equation is

$$
[-d(d-1)-2d+m(m+1)]c=(m-d)(m+d+1)c.
$$

It must vanish, so $d=m$. If two polynomial solutions have the same leading coefficient, their difference also solves the equation, but its degree would be smaller than $m$ unless it vanished. Hence all nonzero polynomial solutions are proportional. It remains to divide $y$ by its value at $1$.

Put $z=1+h$. Then $z^2-1=h(2+h)$ and $u=h^m(2+h)^m$. The lowest power is $2^m h^m$. Taking $m$ derivatives turns this term into $2^m m!$. Every higher power still contains $h$ after differentiation and vanishes at $h=0$. Since $dz/dh=1$, this gives $y(1)=u^{(m)}(1)=2^m m!$. Dividing by this value gives

$$
\boxed{P_m(z)=\frac{1}{2^m m!}\frac{d^m}{dz^m}(z^2-1)^m.}
$$

For $m=0$ the formula gives $P_0=1$ directly. The three terms in the longer calculation above now have a simple origin: they count the ways to assign zero, one or two of the derivatives to the quadratic factor.

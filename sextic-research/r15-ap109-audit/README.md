# An independent tangent-square audit for AP row 45

This calculation reproduces the obstruction on the surviving genus-109 covering of the arithmetic progression row with $N=16829761372931924273$. It starts with the cubic field, the stated $\gamma$, and the given point on the conic. It uses a separately constructed global basis, a polynomial implementation of the residue fields, and Hensel lifting for the nonarchimedean valuations. The original local tables are not inputs. The argument connecting all AP solutions for this row to the surviving covering is given in the [covering construction](../r13-ap-cubic/torsor/README.md).

## The tangent class

Let $K=\mathbf Q(\theta)$, with $\theta^3+30\theta^2+60\theta+12=0$. The covering gives
$$\gamma h^2=2d^2-\theta z^2,\qquad h=\lambda\beta^3,\quad \lambda\in\mathbf Q^*.$$
Choose a common rational scaling so that $d,z$ are coprime integers. This multiplies $h$ by the same rational factor. The conic in projective coordinates $(A,h,z)$ has equation $A^2-2\gamma h^2-2\theta z^2=0$ and $A=2d$. The integral-basis calculation verifies the identity $U^2-2\gamma=2\theta V^2$ for the point $(U,1,V)$. The tangent form
$$j=UA-2\gamma h-2\theta Vz$$
does not vanish at a global source point. A zero would give the tangency point itself since the conic is smooth. Here $V\ne0$ and $U/V$ is nonrational, whereas $A,z$ are rational. This reasoning also excludes vanishing when $z=0$.

At an odd place where $\theta,\gamma$ are units, a primitive conic point evaluates a primitive tangent line there with even valuation whenever the value is nonzero. To see this, use integral projective coordinates sending the tangency point to $(1:0:0)$ and its primitive line to $Z=0$. Smoothness and double tangency give an equation $aXZ+bY^2+cYZ+dZ^2=0$ with $a,b$ units. When $Z$ vanishes in the residue field, reduction forces $Y=0$ and $X$ a unit. Hence $v(Z)=2v(Y)$. A nonvanishing residue gives valuation zero.

In particular, outside $S=\{2,3,5,19,3391,740945129,22713910537\}$, primitiveness of $d,z$ makes the source integral primitive, and the displayed base point is also integral primitive. Thus all valuations of $j$ outside $S$ are even. At the tested odd places above primes of $S$ where $\gamma$ is a unit, $\theta$ is also a unit and the source remains primitive. If $m=\min(0,v(U),v(V))$, the primitive tangent line is obtained by multiplying the line by a uniformizer to power $-m$. Therefore $v(j)\equiv m\bmod 2$, including when $U,V$ have poles. Multiplication by a rational $p$-power changes all local parity bits by the shared vector $(e_{\mathfrak p})_{\mathfrak p\mid p}$.

## Global classes and independent local computation

The field has discriminant 366228 and certified class number two. Let $P_0$ denote the nonprincipal residue-degree-one ideal above 5. It kills the class group after localization. Consequently every element with even valuations outside $S$ is represented modulo squares by an $S$-unit.

The thirteen primes over $S$ give an exponent lattice consisting of tuples whose entries at nonprincipal ideals have even sum. Our explicit lattice basis uses $P_0^2$ and, for every other prime ideal $P$, either $P$ or $P_0P$, according to its ideal class. Principal generators of these ideals, $\pm1$ represented by $-1$, and two fundamental units give sixteen square-class generators. The eight rational classes of $-1$ and the seven primes of $S$ are independent in $K^*/K^{*2}$ since $K$ has odd degree. Instead of choosing representatives, the checker follows all 65,536 masks and divides the invariant counts by 256.

At each of 23, 43 and 103, factors of the defining polynomial are sorted by degree followed by constant-first coefficient tuples. The program enumerates the chart $z=1$ and its point at infinity, solves $\gamma h^2=2d^2-\theta z^2$ separately in the residue fields, and tests a single rational multiplier that turns all $h$ components into cubes. Signs can be chosen independently since $-1$ is a cube. There is at least one nonzero $h$ component at any admissible direction: if $z\ne0$, all the components of $\theta$ cannot equal the same rational residue, and if $z=0$, $d$ is a unit. Thus a common rational cube scaling can be represented by a rational unit modulo $p$ after removing a rational cube power of $p$.

The two signed tangent values satisfy
$$(UA-2\theta Vz-2\gamma h)(UA-2\theta Vz+2\gamma h)=2\theta(VA-Uz)^2.$$
When one residue vanishes, its nonzero local square class follows from the other residue and $2\theta$. A simultaneously vanishing pair raises an error in the exhaustive enumeration. The rational nonsquare gauge flips only odd residue-degree components.

At the bad primes the program computes valuations at simple linear factors by lifting the root of the defining polynomial to sufficient precision, including the denominator valuation. The unique quadratic factor or the double factor at 3391 is handled using $v_p(\operatorname{Nm}a)=\sum f_{\mathfrak p}v_{\mathfrak p}(a)$. Ramification indices enter the rational gauge only. Every value is checked against its exact norm.

| Prime | Raw classes remaining | Modulo the rational classes |
|---:|---:|---:|
| Start | 65536 | 256 |
| 23 | 32768 | 128 |
| 43 | 32768 | 128 |
| 103 | 16384 | 64 |
| 5 | 8192 | 32 |
| 19 | 4096 | 16 |
| 3391 | 2048 | 8 |
| 740945129 | 0 | 0 |

There is also a five-equation contradiction in this particular basis. The required linear functionals at $23,103,5,3391,740945129$ are the decimal bit masks $48700,25660,59392,512,12288$ with respective target bits $1,1,1,0,0$. Their bitwise XOR is zero and their target bits sum to one modulo two.

## Positive control

The genuine arithmetic progression $(1,4,7)$ gives $N=121746$, $d=3,z=4,h=1$, $\gamma=18-16\theta$. An independent noncoincident tangent point is
$$U=(6+28\theta)/(1-2\theta),\qquad V=(16+8\theta)/(1-2\theta).$$
The exact, nonzero tangent value is $j=8\theta\gamma/(1-2\theta)$. The control script factors its ideal in the independently constructed $S$-unit basis for $S=\{2,3,5,19,103,197,397,3391\}$, removes the ideal part, decomposes the remaining ordinary unit, and multiplies everything back to obtain exactly $j$.

The known global class is accepted at all 62 places tested by the planted certificate. At the 56 good primes the Python computation evaluates the actual chart direction $(d/z,1)$ in every residue field of degrees one through three, verifies a common rational cube gauge, and checks the local tangent character against the global class. The six bad primes pass the parity test in each retained component. At 397 one component has $v(U)=v(V)=-1$ and odd tangent valuation, while the other has $v(U)=v(V)=0$ and even tangent valuation.

Run these commands from this directory with Python, SymPy and PARI/GP installed.

    gp -fq basis.gp > basis.json
    python3 audit.py
    gp -fq control.gp > control-basis.json
    python3 control.py

The full sorted local factors, characters, valuations and counts appear in [verified.json](verified.json). The [planted table](control-places.json) records every component of the 62 tests. The portable coefficients for the original tangent are stored in [tangent-data.gp](tangent-data.gp).

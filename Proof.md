# Two sharp widths for the higher D200 pole

## Fixed model and claim

Use \(z=E_{\rm cm}/m_\pi\) and quote rectangle coordinates in micro-units
\(10^6z\). The fixed region is \(R=[7,7.3]+i[-0.140,-0.005]\) in \(z\).
The PC-000166 mass inputs, in lattice units, are

| Particle | Exact mass |
|---|---:|
| π | \(4707198451331841/2^{56}\) |
| Σ | \(3450047884536713/2^{53}\) |
| K | \(5621370997377337/2^{55}\) |
| N | \(2830878552657563/2^{53}\) |

For channels \(\pi\Sigma\) and \(\bar K N\), let \(s_j,d_j\) be the sum
and absolute difference of the masses in pion units. In order, the independent
coefficients \(p=(a,b,c,d)=(A_{00},A_{11},A_{01},B_{01})\) range over

\[
[4.05,4.15]\times[-10.55,-10.45]\times[10.25,10.35]\times[-29.5,-28.5].
\]

On sheet \((-,+)\), put

\[
u_j=\frac{\sqrt{s_j-z}\sqrt{s_j+z}\sqrt{z-d_j}\sqrt{z+d_j}}{2z^2},\qquad
\Delta=z^2/s_0^2-1,\qquad B=c+d\Delta,
\]
\[
D=(1-au_0)(1+bu_1)+B^2u_0u_1.
\]

**Result.** The submitted rectangle \([7141117,7146261]+i[-58900,-54300]\)
has maximum side 5144. The official contour procedure certifies it for every
allowed tuple. A smaller geometric rectangle of width 3559 exists, but no
rectangle of width below 5144 can pass the particular interval procedure.
The difference is numerical overestimation, not additional variation of the pole.

## Uniform pole count and candidate selection

All four square roots are analytic on a neighborhood of \(R\) using the
principal factors: \(s_j-z\) is in the upper half-plane and the other three
arguments are in the right half-plane. The denominator never vanishes there.
Also \(\Re B\ge10.25-29.5[(7.3^2-0.005^2)/s_0^2-1]>6.37\). Thus the
off-diagonal numerator \(B/z\) cannot cancel a zero of \(D\).

For each counterclockwise contour the official verifier encloses \(D\) on
closed segments with **all** parameter intervals present. It bisects until each
image is in an open coordinate half-plane. Adjacent labels cannot be opposite:
they share an endpoint image. An argument lift in each half-plane lies within
a quarter turn of its central direction. Matching lifts at shared endpoints
therefore gives the winding as the sum of the shortest signed label steps,
divided by four. The verifier obtains winding one both on \(R\) and on the
submitted box. The argument principle gives a single zero with multiplicity
one, interior to both contours, for every fixed tuple. The numerator test
makes it a simple amplitude pole.

For selection only, the generator solves four two-dimensional equations:
an endpoint of the real interval and an endpoint of the imaginary interval
of \(D\) vanish simultaneously at a point \(z\). The four projected extremes
are approximately 7141117.889, 7146259.951, −58875.917 and −54348.861.
It rounds the vertical sides outward to hundreds, floors the left coordinate,
and adds one micro-unit beyond the right ceiling to allow segment subdivision.
These numerical transitions are not pole estimates or evidence of inclusion.

## Independent localization

`verify_tightness.py` uses a different determinant, exact binary mass fractions
and 50-place interval arithmetic. For each channel define

\[
W_j=\frac{(s_j^2-z^2)(z^2-d_j^2)}{4z^4},\quad g_j=1/\sqrt{W_j},\quad
F=(g_0-a)(g_1+b)+B^2=D/(u_0u_1).
\]

To check the branch, put \(v=1/z^2\). Then
\(4\Im W_j=\Im v\,[s_j^2+d_j^2-2s_j^2d_j^2\Re v]\).
Here \(\Im v>0\), and for \(x=\Re z\) we have
\(\Re v\le1/x^2<1/(s_jd_j)\). The bracket is positive. The principal
square root of \(W_j\) thus agrees with the factored \(u_j\): continue from
real \(\sqrt{s_jd_j}<x<s_j\), where both limits are positive, through the
lower half-plane with \(x^2>s_jd_j\). No factor vanishes in \(R\).

The derivatives used are

\[
g_j'=g_j\left(\frac z{s_j^2-z^2}-\frac z{z^2-d_j^2}+\frac2z\right),\quad
F_z=g_0'(g_1+b)+(g_0-a)g_1'+4Bdz/s_0^2,
\]
\[
F_p=(-(g_1+b),\ g_0-a,\ 2B,\ 2B\Delta).
\]

For a parameter cell \(P\), pick a midpoint \(p_0\), a numerical center
\(z_0\) and \(C=1/F_z(z_0,p_0)\). Numerical Newton iteration chooses the
center only. On a rectangle \(X\) centered at \(z_0\), integration along
straight line segments encloses the map \(z-CF(z,p)\) by

\[
z_0-CF(z_0,p_0)-\sum_k C F_{p_k}(z_0,P)(P_k-p_{0k})
+[1-CF_z(X,P)](X-z_0).
\]

The script checks strict self-inclusion and \(\sup|1-CF_z(X,P)|<0.211\).
For each parameter choice the map is a contraction of a closed rectangle,
so it has a unique fixed point there. Its root is simple. This argument proves
existence at the following four exact corners without using the contour code.
Here 0 selects the low endpoint, 1 the high endpoint, in the specified order.

| Corner | Open real cell | Open imaginary cell |
|---|---:|---:|
| 1100 | (7141936, 7141937) | (−56717, −56716) |
| 0011 | (7145494, 7145495) | (−56408, −56407) |
| 0101 | (7143566, 7143567) | (−57506, −57505) |
| 1010 | (7143885, 7143886) | (−55656, −55655) |

The first two rows alone force width at least \(7145495-7141936=3559\) for
any uniform integer enclosure. For the reverse geometric bound the program
partitions the coefficient box into \(2\times2\times4\times4=64\) closed cells.
On each it uses half-widths 810 and 670 micro-units. All contractions pass,
all rectangles lie inside \(R\), and all imaginary coordinates lie strictly
between −57750 and −55390. By the uniform uniqueness in \(R\), these local
roots are the same pole on shared faces. The implicit derivative
\(-F_{p_k}/F_z\) has real-part signs \((-,-,+,+)\) on every cell. Thus the
real minimum and maximum occur at 1100 and 0011. The box
\([7141936,7145495]+i[-57750,-55390]\) suffices geometrically. Its larger side
is **3559**, with no assumption that the imaginary extrema occur at corners.

## Sharp lower bound for the official interval algorithm

The following obstruction is specific to the supplied `check.py` and its
40-place Cartesian interval evaluation. A **blocked probe** is a point or
segment for which both coordinate intervals of the determinant contain zero.
It need not contain a true root. No enclosing segment on the same edge can
receive a half-plane label: the fixed expression uses inclusion-preserving
interval additions, products, squares, square roots and divisions with
nonzero denominators. The complex operations compose these real operations;
the rotated square-root chart is fixed, not chosen adaptively. Outward
endpoint rounding preserves inclusion. Consequently a single blocked point
prevents certification of an entire proposed edge, regardless of subdivision.

`verify_checker_limit.py` first verifies the four corner cells and the matching
official upper bound. It then checks the following finite list using the
unaltered determinant and half-plane routines. All coordinates are exact
rationals in micro-units and all integer ranges are inclusive.

1. Write the box as \([L,H]+i[B_0,T]\). The four corners force
   \(L\le7141936\), \(H\ge7145495\), \(B_0\le-57506\), \(T\ge-55655\).
   Both horizontal edges therefore span real coordinates 7145300 and 7142210.
2. At real coordinate 7145300, every integer bottom from −58840 to −57506
   is blocked. At 7142210, every integer top from −55655 to −54380 is blocked.
   Hence \(B_0\le-58841\), \(T\ge-54379\).
3. Both vertical edges now span \(y=-57534\) and \(y_0=-55624.47\). The first
   ordinate blocks every integer left edge from 7141118 to 7141936. The second
   blocks every integer right edge from 7145495 to 7146259.
4. For a possible right edge at 7146260 the two segments from \(y_0\) to
   \(y_0\pm1/8\) are each blocked. Any terminal segment containing \(y_0\)
   has length at least \(4462/2^{14}>1/4\) by step 2 and the depth limit.
   It contains at least one of the two probes, even if \(y_0\) is an endpoint.
   Thus this edge cannot pass either.

It follows that \(H-L\ge7146261-7141117=5144\). The submitted box has height
4600 and width 5144, and both windings pass within the segment budget. This
proves optimality for this checker without treating dependency overestimation
as a physical uncertainty.

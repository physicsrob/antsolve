# Closing the dielectric equation along a metal contact

[Geometry and targets](protocol.md) · [Contour maps](geometry.py) · [Solve and observables](study.py)

## Which currents meet?

Consider the upper half in the $(r,z)$ plane, with coordinates in mm.
The air boundary runs from the centre of the facing disk along the
exposed metal and around the outside of the jacket to the axis at the
tip. The dielectric follows the same path from the first contact circle
to the last, then returns down the metal underneath it.

~~~text
                3                             245          z (mm)
r = 1.5         ┌─────────────────────────────→┐
                │          dielectric          │
r = 1       ┌───●←─────────────────────────────●───┐
            │            perfect metal             │
r = 0       ┘                                      └
           gap                                    tip
~~~

On a directed meridian with tangent $t$ take $n=\hat\phi\times t$.
The two currents are represented by fluxes

$$
q=2\pi r H_\phi,\qquad m=2\pi r E_t/\eta .
$$

On the air side the equivalent electric and magnetic currents are
$q t/(2\pi r)$ and $\eta m\hat\phi/(2\pi r)$. To reconstruct the
dielectric field inside its loop, reverse the signs of **both**.
This reversal also applies to the test functions, so each material
contributes its own ordinary reaction matrix.

* On the air–dielectric faces both fields are continuous tangentially.
  Share $q$ and $m$ between the two systems.
* On the exposed and covered PEC, set $m=0$. Keep a separate electric
  current on the return path along the covered metal. Its tangent is
  $-\hat z$, so a positive $q$ gives physical current in $+\hat z$
  after the interior reversal.
* At each black dot the same $q$ joins **three** traces. It continues
  from exposed metal to the interface in the air problem and from
  the interface to covered metal in the dielectric problem. Each
  integration by parts then closes without an unpaired line charge.

Use continuous quadratic $q$ and discontinuous linear $m$ on straight
panels. Both poles have zero $q$. The upper and lower arms are mirror
images. Reverse the reflected path to preserve $n$ pointing into air.
The axial electric current and azimuthal magnetic current are even,
and the radial electric current is odd. The air matrix includes
coupling between both arms. The material matrix of one annulus is
doubled by symmetry, since the two interiors are disjoint.

## Testing the fields

Use the [earlier outgoing ring integrals](../../assembly/feed/method.md#three-dimensional-green-function)
for each homogeneous domain. They integrate the three-dimensional
Green function over the relative azimuth. The ordinary electric
reaction involves current and divergence. The azimuthal magnetic
current has zero divergence in this mode. The mixed blocks are
opposite transposes. On the shared faces their one-sided jumps
cancel when the two domain equations are added.

For the physical feed we keep the [complete source work](../../assembly/feed/method.md#current-continuity-at-the-disks).
This includes the axial volume current, its terminal charges, its
own direct field and the induced currents on all exposed surfaces.
Calculate three alternative source radii together. Select the 0.5 mm
solution and divide its fields by the computed voltage at 1 A. The
other two source distributions check the
[nonradiating combination](../../assembly/feed/method.md#why-one-combination-cannot-radiate)
that stays inside the gap. If $\gamma_b=2J_1(kb)/(kb)$, the entire
loaded minus bare impedance matrix must be proportional to
$\gamma\gamma^T$.

The solver scales each row and column by the inverse square root of
its diagonal magnitude before factorization. The bare control removes
the jacket and restores the actual rod outline. The transparent
control keeps both loops and replaces the material by air.

## Three power observations

For current coefficients $c$ including the impressed source, normalize
to 1 V peak. Compute

* accepted power from $\operatorname{Re}(1/Z)/2$,
* radiated power by integrating the coherent pattern in air,
* jacket heating from $\operatorname{Re}(c^\dagger D c)/2$,
  with $D$ the sum of the two material reactions.

For an independent surface check integrate inward real power on the
air–dielectric interface,

$$
P_\mathrm{in}=\frac{\eta}{4\pi}\int \operatorname{Re}(q^*m)\frac{ds}{r}.
$$

The integrand vanishes on perfect metal. A discretized equivalent
current can emit a spurious field outside its intended region. Thus
the interior work and the boundary flux can disagree even when the
total real work matches the sum of radiation and interior work.

In the broadside direction $+\hat x$, the phase factor in the radiation
integral is $\exp(jkr\cos\phi)$. The axial electric current contributes
its azimuthal mean $J_0(kr)$. The $\hat z$ projection of
$\hat x\times\hat\phi$ contributes the cosine moment $j J_1(kr)$.
With $g$ the gap width, $I$ the terminal current, and $t_z$ the axial
component of the tangent, this gives

$$
F_z=-\frac{jk\eta}{4\pi}\left[
I g\gamma_b+\int_{\rm air}\big(qt_zJ_0(kr)-jmJ_1(kr)\big)\,ds\right].
$$

Only the air outline and impressed source contribute here.

## Slope and loss

The reported slope is a centred difference of two fully solved
impedances. Both jackets change by the same real increment. A second
calculation holds the unperturbed currents fixed and varies only
the material operator. For a unit **current** source, including the
prescribed coefficient in $c$, let $S$ flip the magnetic coefficients.
Reciprocity makes $SA$ symmetric for the complete reaction matrix $A$.
Since $Ac$ vanishes in the free rows and the prescribed coefficients
have zero derivative,

$$
Z'=c^T S D'c .
$$

This uses an ordinary transpose. No derivative of a heat or power
observable is involved.

There is also a physical bound on the slope. Lorentz reciprocity
between the original material and its perturbation gives, at unit
current, $Z'=-jk\int E\cdot E\,dV/\eta$ in the two jackets. The loss
integral uses $E^*\cdot E$ instead. The triangle inequality gives,
for heating measured at 1 V,

$$
|Z'|\le 2 P_\mathrm{heat}|Z|^2/(-\operatorname{Im}\epsilon_r).
$$

Passing this bound does not establish the phase of the derivative.

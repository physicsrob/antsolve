# What material data support these cases?

## Radiator stock

The [historical evidence](../fixture/README.md) describes an insulated
dipole with an overall length of 203.2 mm. A later account by
[Stearns, Table D and Example 2](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=8)
describes copper and the remaining dielectric of stripped RG-59. It
assumes lossless insulation. This does not establish a measured
conductivity, a cable part number, or the measurement feed line.

[Belden 8241](https://www.belden.com/products/cable/broadcast-cable/sdi-video-coax-cable/8241)
is one example of RG-59 with a copper-covered steel core and polyethylene.
Its 0.023 inch centre is **smaller** than the 0.630 mm in the reconstruction.
The nominal dielectric diameter is 3.71 mm and the nominal propagation
speed is $0.66c$. Ignoring conductor effects, a homogeneous nonmagnetic
TEM line at that speed would have $\epsilon_r\approx2.296$. Use this
as a scale check only. All antenna calculations keep the labelled
dimensions.

## The metal

Use $58$ MS/m for annealed copper at 20 °C, following the
[International Annealed Copper Standard](https://nvlpubs.nist.gov/nistpubs/Legacy/circ/nbscircular31e4.pdf#page=14).
[ASTM B869](https://store.astm.org/standards/b869) covers a 21% conductivity
grade for coaxial centre conductors.
[CommScope, table 1](https://www.spacetv.co.za/wp-content/uploads/2018/11/brochure-crg6uwc-250.pdf#page=1)
illustrates this grade with copper thickness 6% of the radius. Use
that proportion as one plausible construction and half of it as a
separate thin-layer test. At 0.315 mm radius these thicknesses are
18.9 and 9.45 µm. The 21% figure describes bulk DC conduction.
Simply assigning 21% of copper conductivity throughout the RF skin
would put the wrong material at the surface.

For the example core, matching 21% DC conductivity by cross-sectional
area at 6% cladding gives
$\sigma_c/\sigma_{\rm Cu}=1-(1-0.21)/0.94^2$. Use $\mu_r=10-j10$
as an illustrative lossy magnetic load. Keep this same core when
halving the cladding. No steel permeability spectrum was available.
The [bound for every passive underlying impedance](method.md#how-much-can-the-steel-matter)
avoids relying on that choice for the cylindrical surface.

As a separate scale check, assign **all** attenuation in a
[2022 Belden 8241 data sheet](https://assets.alliedelec.com/v1650367111/Datasheets/b9a0c6de39affe4b5c02ccf62e9c8090.pdf#page=1)
to series resistance. For a low-loss line $R'\simeq2 Z_0\alpha$ with
$Z_0=75$ Ω and $\alpha$ in Np/m. The conversion from dB per 100 ft is
$\ln(10)/(20\times30.48)$.

| Frequency | Nominal cable loss | All loss as series resistance relative to our copper wire |
| ---: | ---: | ---: |
| 400 MHz | 7.0 dB/100 ft | 1.50 |
| 700 MHz | 9.7 dB/100 ft | 1.57 |
| 900 MHz | 11.1 dB/100 ft | 1.58 |

The shield and dielectric also dissipate power, and the diameters
differ. This motivates doubling the entire complex metal impedance as
a generous sensitivity test. It places no bound on unknown contact
resistance, corrosion, damaged cladding or the measurement apparatus.

## The dielectric

[Qenos, table 3 and figure 4](https://www.qenos.com/internet/home.nsf/%28LUImages%29/Tech%20Guide%3A%20Thermal%20and%20electrical%20properties%20of%20PE/%24File/144%20QEN%20eX%20TN%20Thermal%20%26%20Electrical%20properties%20of%20PE.pdf#page=3)
lists real permittivities of 2.285 and 2.325 for polyethylene of
different densities at 10 kHz and discusses a small loss maximum near
1 GHz. Its typical loss angles span 50–200 µrad. The polymer table in
[NIST Technical Note 1520](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1520.pdf#page=116)
gives a different example at **3 GHz** with permittivity 2.26 and
loss tangent 0.0003, without an assigned uncertainty. These examples
do not identify the grade of the antenna insulation.

Separate that grade spread from variation **within one material**.
The [NPL guide, §5.3.2](https://www.kirkbymicrowave.co.uk/Support/Links/applications/Dielectric_Measurements/documents/Dielectrics-Good-practice-guide-from-NPL-2003.pdf#page=49)
estimates a real-permittivity decrease below 0.006 between 1 MHz
and 100 GHz for homogeneous polyethylene near 2.3 with RF and
microwave loss angles below 300 µrad. That is a conditional
engineering estimate over a much wider band than the dipole sweep.

Use two different perturbations. First fix $\epsilon'=2.3$ and
set $\tan\delta=0.0003$ over the sweep to isolate loss. Second
choose a passive Debye relaxation with a loss peak at $f_p=1$ GHz,

$$
\epsilon_r(f)=\epsilon_s-\Delta+
 \frac{\Delta}{1+jf/f_p},\qquad
\Delta=\frac{2\epsilon_s t}{1+t}.
$$

This gives loss tangent $t$ at $f_p$ in the solver's $e^{j\omega t}$
convention. Use $\epsilon_s=2.3$ and $t=0.0002$ for the nominal
[frequency variation](inputs.csv). The two alternate material cases
use 2.26 and 2.325 as static starting values with $t=0.0003$.
Applying a 3 GHz literature value as a low-frequency starting point
is a deliberate sensitivity choice. No relaxation parameters were
estimated from the admittance plots.

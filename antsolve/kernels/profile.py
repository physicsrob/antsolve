"""Numerical conventions of the January 1981 NEC-2 listing."""

from dataclasses import dataclass

NEC2_CUTOFF = 1.0  # KH, in wavelengths


@dataclass(frozen=True, slots=True)
class Profile:
    """Keep the listing's independent constants independent of each other."""

    speed_mhz: float = 299.8  # MHz m, MAIN
    soil_loss: float = 59.96  # MAIN, RDPAT
    eta: float = 376.73  # EFLD beyond KH and RDPAT gain
    pi: float = 3.141592654
    two_pi: float = 6.283185308
    radians_per_degree: float = 0.01745329252
    degrees_per_radian: float = 57.29577951
    field_scale: float = 4.771341189  # EKSC and EKSCX
    patch_electric_scale: float = 4.771341188  # UNERE
    patch_radiation_scale: float = 188.365  # FFLDS
    incident_admittance: float = 2.654420938e-3  # ETMNS, RETA
    four_pi: float = 12.56637062  # HINTG
    radiation_scale: float = 29.97922085  # FFLD
    load_scale: float = 1.883698955e9  # imaginary part of LOAD's TPCJ
    romberg_tolerance: float = 1e-4
    romberg_limit: int = 65536
    screen_scale: float = 2367.067  # MAIN, radial screen wire impedance

    def wavelength(self, f_mhz):
        """Wavelength in metres at the given frequency in MHz."""
        return self.speed_mhz / f_mhz


NEC2 = Profile()

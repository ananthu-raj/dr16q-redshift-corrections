import numpy as np

C = 299792.458
BASE = "https://desidata.s3.amazonaws.com/dr1/spectro/redux/iron/zcatalog/v1/"
PROGRAMS = ["main-dark", "main-bright", "sv3-dark", "sv1-dark", "sv1-other", "sv3-bright", "sv1-bright"]
DV_LIST = 10000.0  # km/s, smallest error that gets listed
DV_SAME = 5000.0  # km/s, below this two redshifts count as the same


def velocity(z, z_ref):
    return C * np.abs(np.asarray(z, float) - np.asarray(z_ref, float)) / (1 + np.asarray(z_ref, float))


def unit(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def chord(arcsec):
    return 2 * np.sin(np.radians(arcsec / 3600) / 2)


def agrees_with(z, desi_z, dr16q_z):
    """Which of the two redshifts a third one supports."""
    z = np.asarray(z, float)
    none = ~np.isfinite(z) | (z <= 0)
    return np.select([none, velocity(z, desi_z) < DV_SAME, velocity(z, dr16q_z) < DV_SAME],
                     ["none", "desi", "dr16q"], "other")

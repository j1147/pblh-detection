# The main way to quantify turbulence. Needs some work to see if this is a realistic/meaningful way to do this
def calculate_tke(wind_u, wind_v, wind_w):
    # Zonal velocity (positive = from the west)
    # Meridional velocity (positive = from the south)
    # Vertical velocity (positve = up)

    # TKE calculation
    wind_u = wind_u - wind_u.rolling(Time=80, min_periods=1).mean()
    wind_v = wind_v - wind_v.rolling(Time=80, min_periods=1).mean()
    wind_w = wind_w - wind_w.rolling(Time=80, min_periods=1).mean()
    TKE = 0.5 * (wind_u ** 2 + wind_v ** 2 + wind_w ** 2)

    return TKE

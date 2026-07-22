def calculate_tke(wind_u, wind_v, wind_w):
    # Zonal velocity (positive = from the west)
    # Meridional velocity (positive = from the south)
    # Vertical velocity (positve = up)

    # TKE calculation
    wind_u = wind_u - wind_u.rolling(Time=80, min_periods=1).mean()
    wind_v = wind_v - wind_v.rolling(Time=80, min_periods=1).mean()
    wind_w = wind_w - wind_w.rolling(Time=80, min_periods=1).mean()
    TKE = 0.5 * (wind_u ** 2 + wind_v ** 2 + wind_w ** 2)
    #TKE = 0.5 * (wind_u ** 2 + wind_v ** 2) #* numpy.log(snr)/2

    """

    vert_wind_u = wind_u - wind_u.rolling(Altitude=20, min_periods=1).mean()
    vert_wind_v = wind_v - wind_v.rolling(Altitude=20, min_periods=1).mean()

    horz_wind_u = wind_u - wind_u.rolling(Time=80, min_periods=1).mean()
    horz_wind_v = wind_v - wind_v.rolling(Time=80, min_periods=1).mean()

    TKE_v = 0.5 * (vert_wind_u ** 2 + vert_wind_v ** 2)
    TKE_h = 0.5 * (horz_wind_u ** 2 + horz_wind_v ** 2)

    TKE = (TKE_v + TKE_h)/2
    #"""

    return TKE
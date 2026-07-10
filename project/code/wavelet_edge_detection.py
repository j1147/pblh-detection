from _utilities import *
from derivative import *

from scipy.integrate import trapezoid

# Evaluates the Haar step function for every element in the array
def haar(x):
    base = x
    #locations_of_1 = numpy.where((-0.5 <= x) & (x <= 0))
    #locations_of_neg1 = numpy.where((0 < x) & (x <= 0.5))
    x = numpy.where(
        (-0.5 <= base) & (base <= 0),
        1, base
    )
    x = numpy.where(
        (0 < base) & (base <= 0.5),
        -1, x
    )
    x = numpy.where(
        (base > 0.5) | (base < -0.5),
        0, x
    )

    return x

# column & altitude should already be filtered to (ground, ground + 6)
# column and altitude should be numpy.arrays
def wavelet_transform(column, altitude):
    column = numpy.array(column) # s(z)
    altitude = numpy.array(altitude) # z
    a = 0.2 # dilation (km). something related to the total height. larger = more smoothing

    # Perform wavelet covariance transform at every altitude
    Wf = [
        trapezoid(
            column * haar((altitude - b)/a), # Integrand: s(z) * Haar((z - b)/a)
            altitude # z, also represents the limits
        ) for b in altitude
    ]
    
    #print('Haar:')
    #print(haar((altitude - 2.0)/a))
    #print('Which is of:')
    #print((altitude - 1.0)/a)

    return Wf


def process_column_wct(column, idx=-1, previous_height=None):
    # Convert and slice
    wct_column = column.sel(Altitude=slice(0, 6))
    altitude = numpy.array(wct_column['Altitude'])
    wct_column = numpy.array(wct_column)

    # Get a list of non-nan segments to peform the integration
    segments = []
    active_seg = []

    GOALLL___ = idx == 6

    for i, val in enumerate(wct_column):
        if numpy.isnan(val):

            # If a nan value is encountered and the current segment is non-empty, add it to the list
            if len(active_seg) > 0:
                segments.append(active_seg)
                # Restart the segment
                active_seg = []
                continue

            # Pass over contiguous nans
            continue

        active_seg.append((val, altitude[i]))

    # Don't forget the last segment
    if len(active_seg) > 0:
        segments.append(active_seg)
   
    # Recombine those segments into a list of (column, altitude) pairs, where column and altitude are lists
    segments = [
        list(map(list, zip(*segment))) for segment in segments
    ]

    # Run the WCT on each individual segment to get around missing data. Also attaches altitude metadata
    wct_columns = [
        xarray.DataArray(
            wavelet_transform(wct_column, altitude),
            coords={ 'Altitude': altitude }
        ) for wct_column, altitude in segments
    ]

    if len(wct_columns) == 0:
        return (column, xarray.DataArray([], coords={ 'Altitude': [] }), column), numpy.nan, []

    # Concat all the segments together (there will be gaps in altitude)
    wct_column = xarray.concat(wct_columns, 'Altitude') * 10

    # Find peaks that may correspond to edges
    peaks = numpy.where(
        numpy.nan_to_num(
            numpy.diff(numpy.sign(
                numpy.gradient(wct_column)
            )),
            nan=0
        )
    )[0]
    peak_indexes = peaks
    peaks = wct_column['Altitude'][peaks]

    print('Previous height:', previous_height)
    if previous_height is not None:
        # peak_indexes -> peak_indexes that are within 0.5 of the previous layer's height
        # (contains indexes in the real wct_column)
        peak_indexes = peak_indexes[
            numpy.where(peaks - previous_height < 0.5)
        ]

        colvals = wct_column[peak_indexes]

        layer_height = wct_column['Altitude'][peak_indexes[numpy.nanargmax(colvals)]]

        peaks = peaks[numpy.where(peaks - previous_height < 0.5)]
    else:
        layer_height = wct_column['Altitude'][numpy.nanargmax(wct_column)]
    
    # Returns (filtered column, processed column, unprocessed column), layer height, peaks
    return (column, wct_column, column), layer_height, peaks

def get_wct_column(column, idx=None, previous_height=None):
    (column, wct_column, unprocessed_column), layer_height, peaks = process_column_wct(column, idx=idx, previous_height=previous_height)
    return wct_column, layer_height, peaks, column

def wavelet_2d(TKE):
    alts = []
    previous_height = None
    for t in range(0, len(TKE['Time'])):
        wct_column, layer_height, peaks, unprocessed_column = get_wct_column(TKE[:, t], previous_height=previous_height)
        previous_height = layer_height if (layer_height is not None) and not numpy.isnan(layer_height) else None
        alts.append(layer_height)

    return numpy.array(alts)


def edge_detection_wavelet(awp_file, timerange=None):
    with netCDF4.Dataset(awp_file, 'a') as awp_data:
        # Dimensions
        altitude = awp_data['z'][:]
        time = zip_dates_hours_nc(
            awp_data['Date_Time/Profile_Date'],
            awp_data['Date_Time/Profile_Time']
        )
    
        # Other variables for cleaner data
        lidar_surface = as_xarray_1d('Data_Quality/Lidar_Surface_Altitude', awp_data, time)
    
        # Calculate TKE
        TKE, ac_roll, background = calculate_tke(awp_data, altitude, time)

     # Get rid of data when the aircraft is turning
    lidar_surface = lidar_surface.where(abs(ac_roll) < 2)

    # Slice
    if timerange is not None:
        timerange = slice(left := timerange[0], right := timerange[1])
        lidar_surface = lidar_surface.sel(Time=timerange)
        TKE = TKE.sel(Time=timerange)

        left = bisect_left(time, left)
        right = bisect_right(time, right)
        time = time[left:right]

    TKE_base = TKE.copy()

    # Blur it again
    sigma_x = 5.0
    sigma_y = 2.0
    TKE = TKE.fillna(0)

    TKE = as_xarray(
        gaussian_filter(TKE.transpose(), (sigma_x, sigma_y), mode='constant'),
        None,
        time,
        altitude
    ).where(TKE_base.notnull())

    tke_cmap = 'hot'

    # Plot initial TKE and vertical profiles
    profiles = 20

    
    # Normal profiles
    vertical_profiles(
        TKE, get_wct_column, profiles, lidar_surface, time, scale=0.6, title='WCT performed on TKE columns', xlim=None, ylim=(0, 6),
        plot_peaks=True, plot_processed=True, processed_label='WCT processed'
    )

    computed_pblh = as_xarray_1d_nofile(
        plot_tke_with_layer_height(
            TKE, lidar_surface, wavelet_2d,
            tke_levels=17, upper_tke=20, time=time,
            mixing_layer=None, tke_cmap=tke_cmap,
            title='[WCT METHOD] Layer heights overlayed on WHyMSIE AWP-derived TKE'
        ),
        TKE['Time']
    )
    computed_pblh = as_xarray_1d_nofile(
        plot_tke_with_layer_height(
            TKE, lidar_surface, derivative_2d,
            tke_levels=17, upper_tke=20, time=time,
            mixing_layer=None, tke_cmap=tke_cmap,
            title='[DERIVATIVE METHOD] Layer heights overlayed on WHyMSIE AWP-derived TKE'
        ),
        TKE['Time']
    )

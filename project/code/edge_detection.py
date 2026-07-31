import numpy
import scipy
import xarray
import pandas as pd

from scipy.integrate import trapezoid
from scipy.ndimage import gaussian_filter
from scipy.special import erf

import warnings

# Evaluates the Haar step function for every element in the array
def haar(x):
    base = x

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


def mexican_hat(x):
    x = numpy.array(x)
    return (1 - x ** 2) * numpy.exp(-(x ** 2))

def erf_boundary(x):
    x = numpy.array(x)
    return 0.5 * (erf(x) + 1)

def edge_gaussian(x):
    x = numpy.array(x)
    return -x * numpy.exp(-(x ** 2))

# column and altitude should be numpy.arrays
# a = dilation (km)
# mexican hat settings: a=0.5
def wavelet_transform(column, altitude, a=1.0):
    column = numpy.array(column) # s(z)
    altitude = numpy.array(altitude) # z

    # Perform wavelet covariance transform at every altitude
    Wf = [
        trapezoid(
            column * mexican_hat((altitude - b)/a), # Integrand: s(z) * Haar((z - b)/a)
            altitude # z, also represents the limits
        ) for b in altitude
    ]

    return Wf


# Computes the wavelet transform and returns wct_column (the processed column), layer_height (estimate of PBL), { 'peak_altitudes': peak_altitudes, 'valid': bool } (additional information)
def process_column_wct(column, previous_height=None, idx=-1):
    # Convert and slice
    altitude = numpy.array(column['Altitude'])
    wct_column = numpy.array(column)

    # Ignore blank columns or those that don't have enough variability to contain an edge
    with warnings.catch_warnings(action='ignore'):
        variability = numpy.std(
            wct_column[~numpy.isnan(wct_column)]/numpy.nanmax(wct_column)
        )
        #print(f'STD of #{idx}: {variability}')

        if variability < 0.18 or numpy.all(numpy.isnan(wct_column)):
            return xarray.DataArray(data=[], dims=[ 'Altitude' ], coords={ 'Altitude': [] }), numpy.nan, { 'peak_altitudes': [], 'valid': False }

    # Get a list of non-nan segments to peform the integration
    segments = []
    active_seg = []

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

    # Run the WCT on each individual segment to get around missing data. Also reattaches altitude metadata
    wct_column_segments = [
        xarray.DataArray(
            wavelet_transform(column, altitude),
            coords={ 'Altitude': altitude }
        ) for column, altitude in segments
    ]

    if len(wct_column_segments) == 0:
        warings.warn('no columns survived filtering (this should not happen)')

    # List of peaks that are caused by discontinuities and must be ignored
    index = 0
    invalid_peak_indexes = [
        (index := index + len(segment)) for segment in wct_column_segments
    ]

    # Concat all the segments together (there will be gaps in altitude)
    wct_column = xarray.concat(wct_column_segments, 'Altitude') * 1


    # Find peaks that may correspond to edges
    # Process: take derivative -> get signs of derivative (-1, 0, 1) -> map to edges between -1, 0, and 1 -> get indexes of all places that switch signs
    peak_indexes = numpy.where(
        numpy.nan_to_num(
            numpy.diff(numpy.sign(
                numpy.gradient(wct_column)
            )),
            nan=0
        )
    )[0]

    # Get rid of peaks that arise from discontinuities
    for bad_peak in invalid_peak_indexes:
        peak_indexes = peak_indexes[numpy.where(peak_indexes != bad_peak)]
        peak_indexes = peak_indexes[numpy.where(peak_indexes != bad_peak - 1)]
    
    peak_altitudes = wct_column['Altitude'][peak_indexes]

    # Get rid of bad peaks
    peak_indexes = peak_indexes[numpy.where(peak_altitudes <= 5)]
    peak_altitudes = peak_altitudes[numpy.where(peak_altitudes <= 5)]

    # Peak_indexes: [55, 100, 207]
    # Peak_altitudes: [0.5km, 1.3km, 5km]
    
    try: 
        if previous_height is not None:
            # Various ways of weighting nearby peaks
            # This helps to decide the 'best' height if there is a really large jump between two consecutive points in the data
            # example: at 10:33:01 am the height is 1.2km but then at 10:33:11 am the algorithm has to choose between 1km and 4.6km, which one is more reasonable?
            # Needs some fine tuning, currently just uses some random methods I made up
            # Main idea: return peak with the heighest weighting, where the weighting is controlled by distance from the previous height + factors in what is realistic

            # Peak weighting (inverse distance)
            #peak_weights = wct_column[peak_indexes]/(abs(peak_altitudes - previous_height) + 0.001)

            # Peak weighting (linear distance)
            peak_weights = (wct_column[peak_indexes] ** 2) * (6 - abs(peak_altitudes - previous_height))
            
            layer_height = peak_altitudes[numpy.nanargmax(peak_weights)]

            # Correct for large differences in layer heights
            if (layer_height - previous_height) > 2:
                layer_height = (layer_height + previous_height)/2
        else:
            layer_height = wct_column['Altitude'][
                numpy.nanargmax(wct_column.sel(Altitude=slice(0, 5)))
            ]
    except ValueError:
        layer_height = numpy.nan
        
    # Returns (filtered column, processed column, unprocessed column), layer height, peaks
    return wct_column, None if numpy.isnan(layer_height) else layer_height, { 'peak_altitudes': peak_altitudes, 'valid': True }


# Performs the wavelet on the entire curtain
def wavelet_2d(curtain, get_samples=False):
    boundary_layer = []
    previous_height = None

    samples = []

    for t in curtain['Time']:
        wct_column, layer_height, info = process_column_wct(
            column := curtain.sel(Time=t),
            previous_height=previous_height
        )

        previous_height = layer_height
        boundary_layer.append(layer_height)
        if get_samples:
            samples.append({
                'column': column,
                'wct_column': wct_column,
                'layer_height': layer_height,
                'peak_altitudes': info['peak_altitudes'],
                'time': pd.to_datetime(t.item()).to_pydatetime()
            })

    boundary_layer = xarray.DataArray(
        data=boundary_layer,
        dims=[ 'Time' ],
        coords= { 'Time': curtain['Time'] }
    )

    for i, val in enumerate(boundary_layer):
        if val is not None:
            if val.item() is None:
                boundary_layer[i] = numpy.nan
            else:
                boundary_layer[i] = val.item()
        else:
            boundary_layer[i] = numpy.nan

    return boundary_layer, samples


def filter_curtain(curtain):

    sigma_x = 5.0
    sigma_y = 0#2.0
    filtered_curtain = curtain.fillna(0)

    filtered_curtain = xarray.DataArray(
        data=gaussian_filter(filtered_curtain.transpose(), (sigma_x, sigma_y), mode='constant'),
        dims=[ 'Time', 'Altitude' ],
        coords= { 'Time': curtain['Time'], 'Altitude': curtain['Altitude'] }
    ).transpose().where(curtain.notnull())

    return filtered_curtain

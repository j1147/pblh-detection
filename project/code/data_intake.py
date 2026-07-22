import h5py
import netCDF4
import icartt

import pandas as pd
import xarray
import datetime

import numpy

# Complex, because AWP and HSRL2 aren't on the same plane. mixing_layer is passed as a pandas Series but is returned as an xarray DataArray
def colocate_awp_hsrl2(mixing_layer, DEM, hsrl2_lat, hsrl2_lon, awp_lat, awp_lon, awp_time):

    hsrl2_lat = numpy.array(hsrl2_lat)
    hsrl2_lon = numpy.array(hsrl2_lon)

    awp_lat = numpy.array(awp_lat)
    awp_lon = numpy.array(awp_lon)

    indexes = []
    # Hack: uses the time from AWP to place it correctly on the plot instead of lat-lon (it's still the same location)
    times = []

    # Find the closest (lat, lon) pairs and sync them from both planes
    for i, __ in enumerate(mixing_layer):
        if numpy.isnan(mixing_layer.iloc[i]):
            continue

        lat_diff = abs(hsrl2_lat[i] - awp_lat)
        lon_diff = abs(hsrl2_lon[i] - awp_lon)

        difference = lat_diff + lon_diff
        closest_index = numpy.argmin(difference)

        if difference[closest_index] > 0.1: # Units: degrees
            continue

        indexes.append(i)
        times.append(awp_time[closest_index])

    mixing_layer = mixing_layer.iloc[indexes].droplevel('Lat').droplevel('Lon')

    mixing_layer.index = pd.Index(times, name='Time')
    
    return xarray.DataArray(
        data=[ float(val) for val in mixing_layer ],
        dims=['Time'],
        coords={ 'Time': times }
    )


# Get the closest points
def resample_mixing_layer_to_pblh(mixing_layer, pblh):
    mixing_layer = pd.Series(mixing_layer, index=mixing_layer['Time'])

    mixing_layer = mixing_layer.reindex(mixing_layer.index.union(pblh['Time'])).interpolate(method='time')

    mixing_layer = mixing_layer.loc[pblh['Time']]

    mixing_layer.index = pd.Index(pblh['Time'], name='Time')

    mixing_layer = mixing_layer.to_xarray()

    return mixing_layer


# Deals with xarray's bad habit of converting datetime to datetime64
def normalize_datetime(time):

    if type(time) is list:
        return time

    return pd.to_datetime(time.values).to_pydatetime()


# Adds the AWP's surface detection to HALO
def halo_add_surface(mixing_layer, awp_surface_elevation):
    surface_offset = pd.Series(awp_surface_elevation, index=awp_surface_elevation['Time'])

    surface_offset = surface_offset.reindex(surface_offset.index.union(mixing_layer['Time'])).interpolate(method='time')

    surface_offset = surface_offset.loc[mixing_layer['Time']]

    return mixing_layer + surface_offset


# Utility to get the day from an xarray. Returns a datetime.datetime
def get_xarray_date(data):
    return normalize_datetime(data['Time'])[0]


def get_awp_time(dates, hours):
    time = [
        datetime.datetime.strptime(str(date_hours[0]), '%Y%m%d') + datetime.timedelta(
            hours = hour - 24 if (hour := float(date_hours[1])) >= 24 else hour
        )
        for date_hours in zip(dates, hours)
    ]

    return numpy.array(time)


from dateutil.relativedelta import relativedelta
def get_halo_time(dates, hours):
    time = [
        datetime.datetime.combine(
            datetime.date.fromordinal(int(date_hours[0][0] - 1)), # Must be bugged
            datetime.time.min
        ) + datetime.timedelta(
            hours=hour - 24 if (hour := float(date_hours[1][0])) >= 24 else hour
        ) + relativedelta(
            years=-1
        )
        for date_hours in zip(dates, hours)
    ]

    return numpy.array(time)


# Ensures proper dimensioning on 1D and 2D variables, and places everything into the same format
from bisect import bisect_left, bisect_right
def parse_variables(data, variables, time, altitude, return_dims=False, timerange=None):
    parsed = []

    if timerange is not None:
        timerange = slice(left := timerange[0], right := timerange[1])

    for variable_name in variables:
        variable = data[variable_name]

        # 1D variables
        if len(variable.shape) == 1:
            variable = xarray.DataArray(
                data=variable,
                dims=[ 'Time' ],
                coords={ 'Time': time }
            )
        elif 1 in variable.shape:
            variable = xarray.DataArray(
                data=variable[:, 0] if variable.shape[0] > 1 else variable[0, :],
                dims=[ 'Time' ],
                coords={ 'Time': time }
            )
        else:
            variable = xarray.DataArray(
                data=variable,
                dims=[ 'Time', 'Altitude' ],
                coords={ 'Time': time, 'Altitude': altitude }
            ).transpose()

        if timerange is not None:
            variable = variable.sel(Time=timerange)

        parsed.append(variable)

    if return_dims:
        if timerange is not None:
            left = bisect_left(time, left)
            right = bisect_right(time, right)
            time = time[left:right]

        parsed.extend([time, altitude])

    return parsed
    

# Read in variables from any file
def get_variables(file, variables, return_dims=False, timerange=None):

    if 'HALO' in file:
        with h5py.File(file, 'r') as data:
            time = get_halo_time(
                data['Nav_Data']['gps_date'],
                data['Nav_Data']['gps_time']
            )
            altitude = numpy.array(data['DataProducts/Altitude'][0])/1000

            return parse_variables(data, variables, time, altitude, return_dims=return_dims, timerange=timerange)
    elif 'AWP' in file:
        with netCDF4.Dataset(file, 'a') as data:
            time = get_awp_time(
                data['Date_Time/Profile_Date'],
                data['Date_Time/Profile_Time']
            )
            altitude = numpy.array(data['z'])

            return parse_variables(data, variables, time, altitude, return_dims=return_dims, timerange=timerange)
    elif 'HSRL2-mlh' in file:
        ict = icartt.Dataset(file)

        # Time_Start, Time_Stop, Time_Mid, Latitude, Longitude, GPS_Altitude, DEM_altitude, MLH
        time = ict.data['Time_Mid']
        lat = numpy.array(ict.data['Latitude'])
        lon = numpy.array(ict.data['Longitude'])

        # Atypical format
        starting = datetime.datetime.strptime(file.split('_')[2], '%Y%m%d')
        time = numpy.array([
            starting + datetime.timedelta(seconds=t) for t in time
        ])

        left = 0
        right = None

        if timerange is not None:
            left = bisect_left(time, timerange[0])
            right = bisect_right(time, timerange[1])

        time = time[left:right]
        lat = lat[left:right]
        lon = lon[left:right]
    
        index = pd.MultiIndex.from_arrays([time, lat, lon], names=['Time', 'Lat', 'Lon'])

        parsed = []

        for variable_name in variables:
            variable = ict.data[variable_name]
            parsed.append(pd.Series(variable[left:right], index=index))

        if return_dims:
            parsed.extend([time, lat, lon])

        return parsed
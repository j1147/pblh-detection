import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.dates as mdates

import cartopy
import cartopy.crs as ccrs
import cartopy.io.img_tiles as cigmt

import pandas as pd
import xarray
import datetime

import numpy
import scipy

import warnings


# Shorthand to apply time formatting
from data_intake import get_xarray_date
def postplot_default(figure, axis, timerange, main):
    axis.set_xlabel(f'Time (UTC) on {get_xarray_date(main).strftime('%m-%d-%Y')}')
    axis.set_ylabel('Altitude ($km$)')

    axis.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    figure.autofmt_xdate()
    
def pack_kwargs(**args):
    kwargs = dict()

    for arg in args:
        if args[arg] is not None:
            kwargs[arg] = args[arg]
    return kwargs


# Function to simfply plotting curtains. main must be an xarray. postplot must be a function
def plot_curtain(main, axis=None, figsize=(12 * 1.3, 4 * 1.3), extend=None, levels=None, vmin=None, vmax=None, norm=None, cmap=None, cbar_label=None, cbar_location=None, cbar_pad=None, cbar_ticks=None, xlabel=None, ylabel=None, title=None, xlim=None, ylim=None, timerange=None, supress_show=False, postplot=postplot_default, fname=None):

    if timerange is not None:
        timerange = slice(timerange[0], timerange[1])
        main = main.sel(Time=timerange)

    use_other_axis = axis is not None
    
    if not use_other_axis:
        figure = plt.figure(figsize=figsize, layout='constrained')
        axis = figure.gca()

    qcp = axis.contourf(
        main['Time'],
        main['Altitude'],
        main,
        **pack_kwargs(
            norm=norm,
            extend=extend,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            levels=levels
        )
    )

    postplot(figure, axis, timerange, main)

    if xlabel is not None:
        axis.set_xlabel(xlabel)

    if ylabel is not None:
        axis.set_ylabel(ylabel)

    if title is not None:
        axis.set_title(title)

    if xlim is not None:
        axis.set_xlim(xlim)

    if ylim is not None:
        axis.set_ylim(ylim)

    if use_other_axis:
        axis.colorbar(qcp, **pack_kwargs(
            label=cbar_label,
            extend=extend,
            location=cbar_location,
            pad=cbar_pad,
            ticks=cbar_ticks
        ))
    else:
        figure.colorbar(qcp, ax=axis, **pack_kwargs(
            label=cbar_label,
            extend=extend,
            location=cbar_location,
            pad=cbar_pad,
            ticks=cbar_ticks
        ))

    if not supress_show:
        #plt.tight_layout()
        if fname is not None:
            plt.savefig(fname)
        plt.show()

# Plotter must accept args (figure, axis, samples)
def plot_vertical_profiles(samples=[], plotter=None, ylim=(0, 3.5), scale=0.6, xlabel=None, ylabel=None, fname=None, sample_limit=None, xlabel_top=None, width=2):
    num_samples = len(samples)

    if sample_limit is not None:
        num_samples = min(num_samples, sample_limit)
    figure, axes = plt.subplots(
        1, num_samples,
        figsize=(
            (2 + width * num_samples) * scale,
            (ylim[1]/3.5 * 10) * scale
        )
    )

    for i, sample in enumerate(samples):
        if i >= num_samples:
            break
        axis = axes[i]

        axis.set_ylim(ylim)
        plotter(figure, axis, sample)

        if i == 0:
            if ylabel is not None:
                axis.set_ylabel(ylabel)
        if i > 0:
            axis.tick_params(axis='y', which='both', left=False, right=False, labelleft=False)

    if xlabel is not None:
        #figure.supxlabel(xlabel, y=0.01)
        figure.text(0.5, 0.01, xlabel, ha='center', va='center')
    if xlabel_top is not None:
        #figure.supxlabel(xlabel_top, y=0.99)
        figure.text(0.5, 0.99, xlabel_top, ha='center', va='center')

    plt.tight_layout()
    if fname is not None:
        plt.savefig(fname)
    plt.show()



def plot_flight(lon, lat, subdivisions, bad=[], zoom=7, markersize=10, title='', sister_lonlat=None, fname=None):
    buffer = 0.5
    extent = [
        min(lon) - buffer,
        max(lon) + buffer,
        min(lat) - buffer,
        max(lat) + buffer
    ]

    # Adjust scaling automatically
    width = abs(max(lon) - min(lon) + 2 * buffer)
    height = abs(max(lat) - min(lat) + 2 * buffer)
    #width, height = toScalar(width, height)
    plt.figure(figsize=(8 * width/height, 6))

    map_image = cigmt.OSM()
    axis = plt.axes(projection=map_image.crs)
    axis.set_extent(extent)
    axis.add_image(map_image, zoom)


    colors = ['grey'] * len(lat)

    for start, stop, color, start_time, stop_time in subdivisions:
        colors[start:stop] = [color] * (stop - start)

    #colors = numpy.array(colors).astype(object)
    #colors[bad] = 'green'
    #colors = list(colors)

    
    plt.scatter(
        lon,
        lat,
        transform=ccrs.PlateCarree(),
        c=colors,
        s=10,
    )

    if sister_lonlat is not None:
        plt.scatter(
            sister_lonlat[0],
            sister_lonlat[1],
            transform=ccrs.PlateCarree(),
            c='blue',
            s=5,
        )

    grid = axis.gridlines(
        crs=ccrs.PlateCarree(),
        draw_labels=True,
        linewidth=1,
        color='black',
        alpha=0.3
    )
    grid.top_labels = False
    grid.right_labels = False

    #plt.set_cmap(cmap)
    #plt.colorbar(label=label, pad=0.05 * height/width, extend=extend)
    if title:
        plt.title(title)
    if fname is not None:
        plt.savefig(fname)
    plt.show()
.. meta::
   :description: NWS13 in ADCIRC
   :keywords: adcirc, nws13

.. _nws13:

NWS13
=====

Oceanweather Inc. (OWI) NetCDF Meteorological Input Files

Motivation
----------

A major source of error in ADCIRC can come from the accuracy and representation
of the wind and pressure fields. In order to allow ADCIRC access to high quality
and efficiently stored inputs the following features were added to the existing
:ref:`NWS12 <nws12>` functionality for the newer NetCDF version
:ref:`NWS13 <nws13>`.

.. figure:: /_static/images/user_guide/model_configuration/meteorological_forcing/nws13/overlay_domains.png
   :width: 400px


-  Moving storm-centered grids
-  Grids that can change size
-  Curvilinear grids
-  Arbitrary # of grid overlays
-  New ADCIRC moving interpolation code
-  Arbitrary & irregular timesteps

Some future-proofing attempts:

-  Multi-resolution representation of tropical cyclone wind fields
-  Be able to introduce additional meteorological parameters using the same
   format/NWS input

   -  Possibility to include wind stresses?
   -  Alternative reference heights?
   -  Ice information?
   -  Rainfall?

.. _netcdf_file_schema:

NetCDF File Schema
------------------

This description assumes some familiarity with NetCDF, HDF or other similar
self-describing binary file formats, and in particular features like "groups"
available in HDF5 and NetCDF4. Understanding of NetCDF conventions like Climate
Forecast (CF) may also be helpful. For more information about NetCDF please
visit the links below.

-  https://www.unidata.ucar.edu/software/netcdf/
-  https://www.hdfgroup.org/
-  https://cfconventions.org/
-  https://github.com/Unidata/netcdf4-python
-  https://github.com/pydata/xarray

.. _owi_nws13_convention:

OWI-NWS13 Convention
~~~~~~~~~~~~~~~~~~~~

**NetCDF4 File** contents:

-  Group(s) – 1 group per grid or overlay
-  Variables – U10/V10, PSFC
-  Dimensions – time, yi, xi
-  Attributes – grid rank/priority

**Global Attributes**:

-  *group_order*: space separated list of group names, from lowest to highest
   priority. This list alone sets the overlay order: the first group is the
   base grid, and each later group overwrites the earlier ones where it covers
   the mesh. At most 30 groups are allowed.
-  *conventions*: should include “OWI-NWS13“ (Climate Forecast conventions (CF)
   seemingly don’t support NC groups). ADCIRC does not check this attribute.

**Group Attributes**:

-  *rank*: integer representing the order of overlay/precedence in application
   to nodes. This attribute is informational only: ADCIRC does not read it, and
   the order comes from *group_order*. Keep the two consistent.

**Group Dimensions**:

-  *time* – length of time dimension (at least 2 records per group)
-  *yi* – number of rows in spatial grid description
-  *xi* – number of columns in spatial grid description

**Group Variables**:

-  *U10* (time, yi, xi), U-component of 10m WS (m/s)
-  *V10* (time, yi, xi), V-component of 10m WS (m/s)
-  *PSFC* (time, yi, xi), Surface Pressure (mb)
-  *lon* (yi, xi) or (time, yi, xi), Longitude in Decimal Degrees
-  *lat* (yi, xi) or (time, yi, xi), Latitude in Decimal Degrees
-  *time* (time), integer number of minutes, with units of exactly
   “minutes since YYYY-MM-DD HH:MM:SS” (a ``T`` between date and time is also
   accepted). The units string is read at fixed positions, so it must start
   with ``minutes since`` followed by a single space. Only the first group's
   *time* units are read, so all groups must use the same reference date.
-  *clon* and *clat* (time), optional storm center coordinates for Powell drag

Example
~~~~~~~

| netcdf fort.22 {
|     // global attributes:
|     :group_order = "Main JPM0135" ;
|     :institution = "Oceanweather Inc. (OWI)" ;
|     :conventions = "CF-1.6 OWI-NWS13" ;

|  group: Main {
|      dimensions:
|          yi = 211 ;
|          xi = 221 ;
|          time = 133 ;
|      variables:
|          float lon(yi, xi) ;
|              lon:_FillValue = NaNf ;
|              lon:units = "degrees_east" ;
|              lon:standard_name = "longitude" ;
|              lon:axis = "X" ;
|              lon:coordinates = "time lat lon" ;
|          float lat(yi, xi) ;
|              lat:_FillValue = NaNf ;
|              lat:units = "degrees_north" ;
|              lat:standard_name = "latitude" ;
|              lat:axis = "Y" ;
|              lat:coordinates = "time lat lon" ;
|          int64 time(time) ;
|              time:units = "minutes since 1990-01-01T01:00:00" ;
|              time:calendar = "proleptic_gregorian" ;
|          float U10(time, yi, xi) ;
|              U10:_FillValue = NaNf ;
|              U10:units = "m s-1" ;
|              U10:coordinates = "time lat lon" ;
|          float V10(time, yi, xi) ;
|              V10:_FillValue = NaNf ;
|              V10:units = "m s-1" ;
|              V10:coordinates = "time lat lon" ;
|          float PSFC(time, yi, xi) ;
|              PSFC:_FillValue = NaNf ;
|              PSFC:units = "mb" ;
|              PSFC:coordinates = "time lat lon" ;
|  // group attributes:
|      :rank = 1 ;
|  } // group Main

|  group: JPM0135 {
|      dimensions:
|          time = 133 ;
|          yi = 501 ;
|          xi = 501 ;
|      variables:
|          int64 time(time) ;
|              time:units = "minutes since 1990-01-01T01:00:00" ;
|              time:calendar = "proleptic_gregorian" ;
|          float lat(time, yi, xi) ;
|              lat:_FillValue = NaNf ;
|              lat:units = "degrees_north" ;
|              lat:standard_name = "latitude" ;
|              lat:axis = "Y" ;
|              lat:coordinates = "time lat lon" ;
|          float lon(time, yi, xi) ;
|              lon:_FillValue = NaNf ;
|              lon:units = "degrees_east" ;
|              lon:standard_name = "longitude" ;
|              lon:axis = "X" ;
|              lon:coordinates = "time lat lon" ;
|          float U10(time, yi, xi) ;
|              U10:_FillValue = NaNf ;
|              U10:units = "m s-1" ;
|              U10:coordinates = "time lat lon" ;
|          float V10(time, yi, xi) ;
|              V10:_FillValue = NaNf ;
|              V10:units = "m s-1" ;
|              V10:coordinates = "time lat lon" ;
|          float PSFC(time, yi, xi) ;
|              PSFC:_FillValue = NaNf ;
|              PSFC:units = "mb" ;
|              PSFC:coordinates = "time lat lon" ;
|  // group attributes:
|      :rank = 2 ;
|  } // group JPM0135
| }

Notes
~~~~~

-  Decoupling the yi/xi dimensions from lat/lon allows lat and lon to be 2-d
   arrays by depending on both dimensions
-  Regular grids and Curvilinear grids
-  Non-evenly spaced grids as long as they can be expressed in a 2-d "mesh-grid"
-  Grids that change spatial resolution or position in time (but have consistent
   yi/xi array size)
-  Each group/sub-grid can define the timesteps independently, including start
   and stop times
-  Fill Value (and NetCDF packing/compression), and ieee nan floats supported
-  Grid longitudes must use the same convention as the mesh (for example
   both -180 to 180, or both 0 to 360). Mesh nodes outside a grid's
   longitude/latitude range are not touched by that grid.
-  Mesh nodes not covered by any active grid get zero wind and a pressure of
   1013 mb. A group is active only between its first and last time record.

.. _fort.15_configuration:

fort.15 Configuration
---------------------

**WTIMINC**: configurable grid-to-mesh interpolation timestep in seconds,
separate from the input data timesteps. If the file contains storm-following
grids, there may be some utility in setting this finer than the input
timestep(s). It should not be smaller than the model timestep **DTDP**.

*&owiWindNetcdf* fort.15 namelist with all inputs quoted as strings

-  *NWS13ColdStartString*: required cold start time of simulation formatted as
   'YYYYMMDD.HHMMSS'
-  *NWS13WindMultiplier*: optional wind speed multiplier (**DWM** from
   :ref:`NWS12 <nws12>`)
-  *NWS13File*: optional file name for netCDF file ( *fort.22.nc* default )
-  *NWS13GroupForPowell*: optional group # (position in *group_order*) whose
   *clon*/*clat* are used for Powell drag. The default, 0, uses any group that
   provides them; when several do, the last one in *group_order* wins.

*NWS13ColdStartString* is the date and time of model time zero (the cold
start), also when hot starting. NWS = 13 and NWS = -13 behave the same.

*example*:

 &owiWindNetcdf NWS13File='fort.22.nc' NWS13ColdStartString='20000706.000000' /

Suggestions
-----------

-  Keep the spatial and temporal resolutions to only what is required
-  Add sub-grids, more complex time dimensions, and complex lat/lon grid
   definitions only as necessary by sub-grid/group
-  In most cases 1-hourly specified--if you have a moving-grid overlay and can
   rely on the built-in moving-aware interpolation
-  Avoid discontinuities between overlays/grids
-  Best case: the lowest rank grid should just be a less resolved version of
   exact same higher resolution fields that will be overlaid
-  Lowest rank grid should probably cover the entire domain/mesh, and the entire
   model run time period

.. _interpolation_details:

Interpolation Details
---------------------

.. figure:: /_static/images/user_guide/model_configuration/meteorological_forcing/nws13/Ch_maxmin_interp_timeseries.png
   :width: 300px


.. figure:: /_static/images/user_guide/model_configuration/meteorological_forcing/nws13/Ch_movegrid_interp_spatial.png
   :width: 300px


The NWS13 met module implements a multi-step interpolation
procedure, primarily to minimize aliasing of the wind and pressure fields in
time and space.

The process occurs as follows:

.. _step_1_timespace_on_input_grids:

Step 1: Time/space on input grid(s)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Input fields are interpolated on the input grid (in time, and space if
necessary) to the intermediate timesteps specified in the *fort.15* parameter
**WTIMINC**. For moving grids the longitude and latitude arrays are also
interpolated linearly in time.

Wind speed is interpolated separately from the wind components, here and in
Step 2: the interpolated U/V give only the direction, and the wind vector is
then rescaled to the interpolated speed. This avoids the loss of speed that
linear interpolation of the components causes where the wind turns.

.. _step_2_apply_intermediate_input_grid_to_mesh:

Step 2: Apply intermediate input grid to mesh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The gridded intermediate timesteps are interpolated in space on to the ADCIRC
mesh, appropriately overlaying multiple input grids in *group_order* order.
Each mesh node is interpolated from the four corners of the grid cell that
contains it; a cell with a missing (NaN) corner is not used for that grid.
At this point the inputs are represented on the mesh at **WTIMINC** timesteps.

**NB:** For the lowest ranked overlay (the first group in *group_order*), the
grid-to-mesh interpolation weights are pre-computed from its first time
record, which means that this grid cannot be a storm-following moving grid.
For all additional overlays, the weights are dynamically updated.

.. _step_3_time_interpolation_to_model_timestep:

Step 3: Time interpolation to model timestep
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At each model computational timestep (**DTDP**) the inputs at intermediate
timesteps as represented on the mesh are interpolated in time to the appropriate
model timestep node-by-node.

.. figure:: /_static/images/user_guide/model_configuration/meteorological_forcing/nws13/nws13_interp1.png
   :width: 800px


.. figure:: /_static/images/user_guide/model_configuration/meteorological_forcing/nws13/nws13_interp2.png
   :width: 800px




.. raw:: html

   <style>
   .wrap-table th, .wrap-table td {
     white-space: normal !important;
     word-wrap: break-word !important;
     max-width: 100% !important;
     overflow-wrap: break-word !important;
     hyphens: auto !important;
   }
   </style>

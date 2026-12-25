

### Required to load the correct OpenSSL libraries on NAS
def fix_openssl_for_kerberos():
    import ctypes
    try:
        ctypes.CDLL("/lib64/libcrypto.so.1.1", mode=ctypes.RTLD_GLOBAL)
        ctypes.CDLL("/lib64/libssl.so.1.1", mode=ctypes.RTLD_GLOBAL)
    except OSError as e:
        print("\nWarning: Could not preload OpenSSL")
        print(e)
        print("\nContinuing with default libraries\n")

fix_openssl_for_kerberos()
###

import tecplot
import os
import numpy as np

# Run this script with "-c" to connect to Tecplot 360 on port 7600
# To enable connections in Tecplot 360, click on:
#   "Scripting" -> "PyTecplot Connections..." -> "Accept connections"
import sys
if '-c' in sys.argv:
    tecplot.session.connect()

# get path to the TEC folder
TEC_path = os.path.join(os.getcwd(),'TEC')
# get contents of the TEC folder
if (os.path.exists(TEC_path)):
    TEC_contents = os.listdir(TEC_path)

# save paths to tecplot files in the TEC folder
TEC_files = []
for file in TEC_contents:
    if '.plt' in file:
        TEC_files.append(os.path.join(TEC_path,file))

# clear data and start with a new frame
tecplot.new_layout()

# load the 3D data
data_3D = tecplot.data.load_tecplot(TEC_files,read_data_option=tecplot.constant.ReadDataOption.Replace)

# print("Integrate [1] VariableOption='Scalar' XOrigin=0 YOrigin=0 ZOrigin=0 ScalarVar=13 Absolute='F' ExcludeBlanked='T' XVariable=1 YVariable=2 ZVariable=3 IntegrateOver='Cells' IntegrateBy='TimeStrands' IRange={MIN =1 MAX = 0 SKIP = 1} JRange={MIN =1 MAX = 0 SKIP = 1} KRange={MIN =1 MAX = 0 SKIP = 1} PlotResults='T' PlotAs='Poloidal Magnetic Flux' TimeMin=" + str(round(min(data_3D.solution_times),2)) + " TimeMax=" + str(round(max(data_3D.solution_times),2)))

# save the active frame as frame
frame = tecplot.active_frame()
# set the width and height of frame
frame.width = 12; frame.height = 8
# hide the border of the frame
frame.show_border = False
# set the plot type of the active frame to Cartesian3D
frame.plot_type = tecplot.constant.PlotType.Cartesian3D
# # we will plot on the plot of the current frame
# plot = frame.plot()
# can do the above 2 commands at once using:
plot = frame.plot(tecplot.constant.PlotType.Cartesian3D)

# don't plot any surfaces
frame.plot().fieldmap(0).surfaces.surfaces_to_plot = tecplot.constant.SurfacesToPlot.None_

# execute equations nessecary for integration
tecplot.data.operate.execute_equation( \
    '{Br} = ({Bx}*{X}+{By}*{Y}+{Bz}*{Z})/sqrt({X}**2 + {Y}**2 + {Z}**2)\n' \
    '{Bp} = (-{Y}*{Bx} + {X}*{By})/sqrt({X}**2 + {Y}**2)\n' \
    '{Ra} = sqrt({X}**2+{Y}**2+{Z}**2)\n' \
    '{r/R}={Ra}/695.7e8\n' \
    '{theta} = ACOS({Z}/{Ra}) * 180 / 3.14159265359\n' \
    '{radInd} = if({r/R} < 0.94, 0, if({r/R} > 0.96, 0, 1))')


### set axes properties

## set the x axis properties
# x axis variable is X
plot.axes.x_axis.variable = data_3D.variable('X')

## set the y axis properties
# y axis variable is Y
plot.axes.y_axis.variable = data_3D.variable('Y')

## set the y axis properties
# z axis variable is Z
plot.axes.z_axis.variable = data_3D.variable('Z')


## Do variable blanking to mimic integral bounds
plot.value_blanking.active = True
# only blank if all corners are blanked
plot.value_blanking.cell_mode = tecplot.constant.ValueBlankCellMode.PrimaryValue

# set the blanking variable
plot.value_blanking.constraint(0).variable = frame.dataset.variable('theta')
# compare to a constant
plot.value_blanking.constraint(0).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(0).comparison_operator = tecplot.constant.RelOp.GreaterThan
# set the constant
plot.value_blanking.constraint(0).comparison_value = 20
plot.value_blanking.constraint(0).active = True

# set the blanking variable
plot.value_blanking.constraint(1).variable = frame.dataset.variable('radInd')
# compare to a constant
plot.value_blanking.constraint(1).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(1).comparison_operator = tecplot.constant.RelOp.LessThan
# set the constant
plot.value_blanking.constraint(1).comparison_value = 0.5
plot.value_blanking.constraint(1).active = True

tecplot.macro.execute_extended_command(command_processor_id='CFDAnalyzer4',
    command="Integrate [1] VariableOption='Scalar' XOrigin=0 YOrigin=0 ZOrigin=0 ScalarVar=13 Absolute='F' ExcludeBlanked='T' XVariable=1 YVariable=2 ZVariable=3 IntegrateOver='Cells' IntegrateBy='TimeStrands' IRange={MIN =1 MAX = 0 SKIP = 1} JRange={MIN =1 MAX = 0 SKIP = 1} KRange={MIN =1 MAX = 0 SKIP = 1} PlotResults='T' PlotAs='Poloidal Magnetic Flux' TimeMin=" + str(round(min(data_3D.solution_times),2)) + " TimeMax=" + str(round(max(data_3D.solution_times),2)))


frames = []
for iframe in tecplot.frames():
    print(iframe.name)
    frames.append(iframe)

# frames[2].activate
print(frames)

# print(tecplot.active_frame().name)
# frames[0].activate()
# print(tecplot.active_frame().name)
frames[1].activate()
print(tecplot.active_frame().name)
frame = tecplot.active_frame()
# set the width and height of frame
frame.width = 12; frame.height = 8
# hide the border of the frame
frame.show_border = False

tecplot.data.save_tecplot_plt('poloidal_flux.plt',include_text=False,include_geom=False,include_data_share_linkage=True,associate_with_layout=False)

print("Making picture")
tecplot.export.save_png('flux1.png', width=1920, region=tecplot.constant.ExportRegion.CurrentFrame)

print("\n")
























frames[0].activate()
print(tecplot.active_frame().name)
frame = tecplot.active_frame()

plot = frame.plot()


### set axes properties

## set the x axis properties
# x axis variable is X
plot.axes.x_axis.variable = data_3D.variable('X')

## set the y axis properties
# y axis variable is Y
plot.axes.y_axis.variable = data_3D.variable('Y')

## set the y axis properties
# z axis variable is Z
plot.axes.z_axis.variable = data_3D.variable('Z')


## Do variable blanking to mimic integral bounds
plot.value_blanking.active = True
# only blank if all corners are blanked
plot.value_blanking.cell_mode = tecplot.constant.ValueBlankCellMode.PrimaryValue

# set the blanking variable
plot.value_blanking.constraint(0).variable = frame.dataset.variable('theta')
# compare to a constant
plot.value_blanking.constraint(0).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(0).comparison_operator = tecplot.constant.RelOp.LessThan
# set the constant
plot.value_blanking.constraint(0).comparison_value = 40
plot.value_blanking.constraint(0).active = True

# set the blanking variable
plot.value_blanking.constraint(1).variable = frame.dataset.variable('theta')
# compare to a constant
plot.value_blanking.constraint(1).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(1).comparison_operator = tecplot.constant.RelOp.GreaterThan
# set the constant
plot.value_blanking.constraint(1).comparison_value = 90
plot.value_blanking.constraint(1).active = True

# set the blanking variable
plot.value_blanking.constraint(2).variable = frame.dataset.variable('r/R')
# compare to a constant
plot.value_blanking.constraint(2).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(2).comparison_operator = tecplot.constant.RelOp.LessThan
# set the constant
plot.value_blanking.constraint(2).comparison_value = 0.7
plot.value_blanking.constraint(2).active = True

# set the blanking variable
plot.value_blanking.constraint(3).variable = frame.dataset.variable('r/R')
# compare to a constant
plot.value_blanking.constraint(3).compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
# blank if blanking variable is greater than the constant
plot.value_blanking.constraint(3).comparison_operator = tecplot.constant.RelOp.GreaterThan
# set the constant
plot.value_blanking.constraint(3).comparison_value = 0.725
plot.value_blanking.constraint(3).active = True



tecplot.macro.execute_extended_command(command_processor_id='CFDAnalyzer4',
    command="Integrate [1] VariableOption='Scalar' XOrigin=0 YOrigin=0 ZOrigin=0 ScalarVar=14 Absolute='F' ExcludeBlanked='T' XVariable=1 YVariable=2 ZVariable=3 IntegrateOver='Cells' IntegrateBy='TimeStrands' IRange={MIN =1 MAX = 0 SKIP = 1} JRange={MIN =1 MAX = 0 SKIP = 1} KRange={MIN =1 MAX = 0 SKIP = 1} PlotResults='T' PlotAs='Toroidal Magnetic Flux' TimeMin=" + str(round(min(data_3D.solution_times),2)) + " TimeMax=" + str(round(max(data_3D.solution_times),2)))


frames = []
for iframe in tecplot.frames():
    print(iframe.name)
    frames.append(iframe)

# frames[2].activate
print(frames)


# print(tecplot.active_frame().name)
# frames[0].activate()
# print(tecplot.active_frame().name)
frames[1].activate()
print(tecplot.active_frame().name)
frame = tecplot.active_frame()
# set the width and height of frame
frame.width = 12; frame.height = 8
# hide the border of the frame
frame.show_border = False

tecplot.data.save_tecplot_plt('toroidal_flux.plt',include_text=False,include_geom=False,include_data_share_linkage=True,associate_with_layout=False)

print("Making picture")
tecplot.export.save_png('flux2.png', width=1920, region=tecplot.constant.ExportRegion.CurrentFrame)

print("\n")

















tecplot.new_layout()

load_files = ['poloidal_flux.plt','toroidal_flux.plt']

flux_data = tecplot.data.load_tecplot(load_files)


# save the active frame as frame
frame = tecplot.active_frame()
# set the width and height of frame
frame.width = 12; frame.height = 8
# hide the border of the frame
frame.show_border = False
# set plot type to Cartesian 2D and plot on the plot of the current frame
plot = frame.plot(tecplot.constant.PlotType.XYLine)

# set the area to be used by the axes
plot.axes.viewport.left = 11
plot.axes.viewport.right = 89
plot.axes.viewport.top = 97.5
plot.axes.viewport.bottom = 7.5

# execute equation to get years
tecplot.data.operate.execute_equation('{Year} = {Solution Time}/365.25\n' \
                                      '{Normalized Poloidal Magnetic Flux} = {Poloidal Magnetic Flux}/' + str(np.abs(flux_data.zone(0).values('Poloidal Magnetic Flux').max())) + '\n' \
                                      '{Normalized Toroidal Magnetic Flux} = {Toroidal Magnetic Flux}/' + str(np.abs(flux_data.zone(1).values('Toroidal Magnetic Flux').max())))


# turn off all default linemaps
for i in range(plot.num_linemaps):
    plot.linemap(i).show = False


poloidal_map = plot.add_linemap(name='Poloidal Magnetic Flux', zone=flux_data.zone(0), x=flux_data.variable('Year'), 
                    y=flux_data.variable('Poloidal Magnetic Flux'))

poloidal_map.line.color = tecplot.constant.Color.Red

poloidal_map.line.line_pattern = tecplot.constant.LinePattern.Solid

poloidal_map.x_axis = plot.axes.x_axis(0)
poloidal_map.y_axis = plot.axes.y_axis(0)

    
toroidal_map = plot.add_linemap(name='Toroidal Magnetic Flux', zone=flux_data.zone(1), x=flux_data.variable('Year'),
                    y=flux_data.variable('Toroidal Magnetic Flux'))

toroidal_map.line.color = tecplot.constant.Color.Blue

toroidal_map.line.line_pattern = tecplot.constant.LinePattern.Dashed

toroidal_map.x_axis = plot.axes.x_axis(0)
toroidal_map.y_axis = plot.axes.y_axis(1)

# change all linemaps
for i in range(plot.num_linemaps):
    plot.linemap(i).symbols.show = False


### set axes properties
## set the x axis properties
# label the x axis
plot.axes.x_axis(0).title.text = 'Time (Years)'
# use user-defined title text for the title
plot.axes.x_axis(0).title.title_mode = tecplot.constant.AxisTitleMode.UseText

plot.axes.x_axis(0).line.alignment = tecplot.constant.AxisAlignment.WithGridMin

## set the y axis properties
# label the y axis
plot.axes.y_axis(0).title.text = "Poloidal Magnetic Flux"
# use variable name for the title
plot.axes.y_axis(0).title.title_mode = tecplot.constant.AxisTitleMode.UseVarName
# move the axis farther from the plot
plot.axes.y_axis(0).title.offset = 8.5

plot.axes.y_axis(0).line.alignment = tecplot.constant.AxisAlignment.WithGridMin


## set the y axis properties
# label the y axis
plot.axes.y_axis(1).title.text = "Toroidal Magnetic Flux"
# use variable name for the title
plot.axes.y_axis(1).title.title_mode = tecplot.constant.AxisTitleMode.UseVarName
# move the axis farther from the plot
plot.axes.y_axis(1).title.offset = 8.5

plot.axes.y_axis(1).line.alignment = tecplot.constant.AxisAlignment.WithGridMax
            
            
plot.legend.show = True
plot.legend.anchor_alignment = tecplot.constant.AnchorAlignment.TopCenter
plot.legend.position = (50,99)

# fit data to the view
plot.view.fit()

print('Making picture')
tecplot.export.save_png('flux.png', width=1920, region=tecplot.constant.ExportRegion.CurrentFrame)

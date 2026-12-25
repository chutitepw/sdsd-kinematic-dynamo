'''
Tecplot portion of post processing for solar dynamo simulations.

Written by Russell Hankey, last updated 09/02/2025

Uses post processed data files produced through fortran post processor. Uses Tecplot through python to make all figures according to a repeatable standard.

More updates to come.


Version     Update
25.08.04    Started with code that creates figures from the post processed files.
            Created graphing through Tecplot for the report files.

25.08.07    Added toggles to choose whether to post process each type of file.
            Added the choice for logarithmic or linear scaling for the reports.

25.08.29    Added function to load the correct OpenSSL libraries so that this code works on the NAS systems.
            Added support for the -h argument, for help.
            Added support for other arguments, to turn off the post processing of specific figures.

25.09.02    Added support for 3D data (Mollweide and isosurface videos).
            Added additional arguments to disable 3D post processing.
            Added arguments to disable creation of .mp4 or sets of .png files for vidoes.
            Added code to save the modified 3D post processing files so time is saved if this code has to be run multiple times.

25.09.28    Changed the default directory for tecplot files to be new_TEC (probably not nessecary and will be undone)
            Added a new output for the butterfly diagram for current helicity
            Changed the default directory for postProcess files to be new_postProcess (probably will stay this way)
'''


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


import os
import numpy as np
import tecplot

# define the directory to store the outputs
visuals_path = os.path.join(os.getcwd(),'Visuals')

# Define properties of output visuals as lists of lists
# [variable name, name on legend, lower bound, upper bound, level resolution, output width resolution]
timeLonAvgVars = [['Epol',r'$E_{pol}$',1e2,1e7,10,960]]

# [variable name, name on legend, lower bound, upper bound, number of levels, nondim radius to slice at, output width resolution]
butterflyVars = [['Br',r'$B_r$',-100,100,21,1,1920],
                 ['Bp',r'$B_\phi$',-5000,5000,21,0.7,1920],
                 ['Current Helicity',r'Current Helicity',-5e-22,5e-22,21,0.7,1920]]

# [variable name, name on legend, lower bound, upper bound, level resolution, output width resolution]
radAvgVars = [['Etor',r'$E_{tor}$',1e3,1e8,10,1920],
              ['Epol',r'$E_{pol}$',1e2,1e7,10,1920]]

# [variable name, name on legend, lower bound, upper bound, number of levels, output width resolution]
vidVars = [['Br',r'$B_r$',-250,250,21,960],
           ['Bt',r'$B_\theta$',-250,250,21,960],
           ['Bp',r'$B_\phi$',-5000,5000,21,960],
           ['divB',r'$\nabla\cdot\mathbf{B}$',-1e-8,1e-8,21,960]]

# [file name, plots]
# plots: [plot1, plot2, ...]
# plot1: [line1, plot1 scale, line2, plot2 scale, ...]
# line1: [name in file, line or symbol, color for line or symbol]
toReport = [['resid',[[[['Residual_sum','line',tecplot.constant.Color.Blue]],'log']]],
            ['divB',[[[['divB','line',tecplot.constant.Color.Blue]],'log']]],
            ['energy',[[[['magE','line',tecplot.constant.Color.Blue]],'log']]],
            ['iterTime',[[[['time_per_iter','line',tecplot.constant.Color.Blue]],'log']]],
            ['newPerturbations',[[[['Theta(deg)',tecplot.constant.GeomShape.Circle,tecplot.constant.Color.Blue]],'lin'],[[['Phi(deg)',tecplot.constant.GeomShape.Circle,tecplot.constant.Color.Blue]],'lin']]],
            ['pickPertTime',[[[['maxBpNH','line',tecplot.constant.Color.Blue],['maxBpSH','line',tecplot.constant.Color.Red]],'log']]],
            ['unsignedSurfFlux',[[[['flux','line',tecplot.constant.Color.Blue]],'log']]]]

# [variable name, name on legend, supplemental LaTeX, lower bound, upper bound, number of levels, output width resolution]
mollweideVars = [['Br',r'$B_r$',r'$B_r$ on Photosphere',0.999,-1000,1000,9,960]]

# [nondim background isosurface radius (0 removes this), isosurface variable name, contour variable name, name on legend for contour variable, supplemental LaTeX, values to create isosurfaces at, countour lower bnd, contour upper bnd, contour num levels, output width resolution]
isosurfaceVars = [[0.7,'Bp','Bp',r'$B_\phi$',r'Isosurface of $B_\phi$',[-10000,10000],-15000,15000,21,960],
                  [0.7,'sBrBt','Br',r'$B_r$',r'Isosurface of $\sqrt{B_r^2+B_\theta^2}$',[10000],-10000,10000,21,960]]


def print_help_message():
    print("Python code to plot Tecplot files returned by SDSD.")
    print("Written by Russell Hankey. Last updated 9/2/2025.")
    print("\nThis code is meant to load in Tecplot files written by the Fortran post processing code. A future update may enable this code to create the same figures without needing to run the Fortran code first.")
    print("\nA directory labeled 'Visuals' will be placed in the same directory as this code. This code will read from the 'postProcess' directory, any directories that start with a number (for the reports), and the 'TEC' directory.")
    print("\nThis code has the following options:")
    print("\t-h\t\t\t\tPrint this help message and exit\n")
    print("\t-reports=<true,false>\t\tCreate figures of the reports.\n\t\t\t\t\t\tDefault: -reports=true\n")
    print("\t-butterfly=<true,false>\t\tCreate the butterfly figures.\n\t\t\t\t\t\tDefault: -butterfly=true\n")
    print("\t-radAvg=<true,false>\t\tCreate the radially averaged figures.\n\t\t\t\t\t\tDefault: -radAvg=true\n")
    print("\t-lonAvgVids=<true,false>\tCreate the longitudinally averaged videos.\n\t\t\t\t\t\tDefault: -lonAvgVids=true\n")
    print("\t-tLonAvg=<true,false>\t\tCreate the time averaged figure of the longitudinal averaged figures.\n\t\t\t\t\t\tDefault: -tLonAvg=true\n")
    print("\t-do3D=<true,false>\t\tLoad and modify the full 3D data files. Must be true to do Mollweide and isosurfaces.\n\t\t\t\t\t\tDefault: -do3D=true\n")
    print("\t-Mollweide=<true,false>\t\tCreate the Mollweide videos.\n\t\t\t\t\t\tDefault: -Mollweide=true\n")
    print("\t-Isosurfaces=<true,false>\t\tCreate the Isosurface videos.\n\t\t\t\t\t\tDefault: -Isosurfaces=true\n")
    print("\t-vid_mp4=<true,false>\t\tCreate mp4 videos.\n\t\t\t\t\t\tDefault: -vid_mp4=true\n")
    print("\t-vid_png=<true,false>\t\tCreate sets of pngs for videos.\n\t\t\t\t\t\tDefault: -vid_png=true\n")

    exit()


# Run this script with "-c" to connect to Tecplot 360 on port 7600
# To enable connections in Tecplot 360, click on:
#   "Scripting" -> "PyTecplot Connections..." -> "Accept connections"
import sys

vid_mp4 = False
vid_png = True

doTimeLonAvg = True
doButterfly = True
doRadAvg = True
doLonAvgVids = True
doReports = True

do3D = False
doMollweide = True
doIsosurfaces = False

for argument in sys.argv:
    argin = argument.lower().split()

    if '-c' in argin:
        tecplot.session.connect()
    
    if '-h' in argin:
        print_help_message()

    if '-reports=false' in argin:
        doReports = False
    if '-butterfly=false' in argin:
        doButterfly = False
    if '-radavg=false' in argin:
        doRadAvg = False
    if '-lonavgvids=false' in argin:
        doLonAvgVids = False
    if '-tlonavg=false' in argin:
        doTimeLonAvg = False
    if '-do3D=false' in argin:
        do3D = False
    if '-mollweide=false' in argin:
        doMollweide = False
    if '-isosurfaces=false' in argin:
        doIsosurfaces = False
    if '-vid_mp4=false' in argin:
        vid_mp4 = False
    if '-vid_png=false' in argin:
        vid_png = False

# get path to the postProcess folder
postProcess_path = os.path.join(os.getcwd(),'new_postProcess')
# get contents in the postProcess folder
if (os.path.exists(postProcess_path)):
    postProcess_contents = os.listdir(postProcess_path)

# get path to lonAvg folder
lonAvg_path = os.path.join(postProcess_path,'lonAvg')
# get contents of lonAvg folder
if (os.path.exists(lonAvg_path)):
    lonAvg_contents = os.listdir(lonAvg_path)

# get path to the report folders
reports_path = []
for folder in os.listdir(os.getcwd()):
    if os.path.isdir(folder) and folder[0].isdigit():
        reports_path.append(os.path.join(os.getcwd(),folder))

# get path to the TEC folder
TEC_path = os.path.join(os.getcwd(),'new_TEC')
# get contents of the TEC folder
if (os.path.exists(TEC_path)):
    TEC_contents = os.listdir(TEC_path)


os.makedirs(visuals_path,exist_ok=True)
for name,_,_,_,_,_ in vidVars:
    os.makedirs(os.path.join(visuals_path,'2DFrames',name),exist_ok=True)

for name,_,_,sliceAt,_,_,_,_ in mollweideVars:
    os.makedirs(os.path.join(visuals_path,'3DFrames','mollweide_'+name+'_'+str(sliceAt)),exist_ok=True)

for _,name,_,_,_,_,_,_,_,_ in isosurfaceVars:
    os.makedirs(os.path.join(visuals_path,'3DFrames','isosurface_'+name),exist_ok=True)

if (os.path.exists(postProcess_path)):
    # save paths to tecplot files in the postProcess folder
    postProcess_file = []
    for file in postProcess_contents:
        if '.plt' in file:
            postProcess_file.append(os.path.join(postProcess_path,file))
    # print(postProcess_file)
    # print(postProcess_file[0].split(postProcess_path)[1])

if (os.path.exists(lonAvg_path)):
    # save paths to tecplot files in the lonAvg folder
    lonAvg_files = []
    for file in lonAvg_contents:
        if '.plt' in file:
            lonAvg_files.append(os.path.join(lonAvg_path,file))
    # print(lonAvg_file)

# save paths to report files in the report folders
report_files = []
for folder in reports_path:
    for file in os.listdir(folder):
        if '.out' in file:
            report_files.append(os.path.join(folder,file))

if (os.path.exists(os.path.join(os.getcwd(),'TEC_additionalVariables.plt'))):
    TEC_files = os.path.join(os.getcwd(),'TEC_additionalVariables.plt')
    print("Using Previously Computed TEC Data for 3D Post-Processing\n")
    previous_3D_data_exists = True
elif (os.path.exists(TEC_path)):
    # save paths to tecplot files in the TEC folder
    previous_3D_data_exists = False
    TEC_files = []
    for file in TEC_contents:
        if '.plt' in file:
            TEC_files.append(os.path.join(TEC_path,file))



if doReports:
    ### convert report data to tecplot format
    report_files_tec = []
    for filename in report_files:
        report = filename.split(os.sep)[-1].split(".")[0]
        newfilename = filename.split(".")[:-1]
        newfilename = ".".join(newfilename) + ".plt"
        with open(newfilename, "w") as newfile:
            with open(filename, "r") as file:
                lines = file.readlines()
                if (len(lines)-1 == 0):
                    continue

                # write header
                newfile.write('TITLE="' + report + '"\n')
                header = lines[0].split()
                newfile.write('VARIABLES=')
                for var in header:
                    newfile.write('"' + var + '" ')
                newfile.write('\n')

                newfile.write('ZONE I=' + str(len(lines)-1) + ' DATAPACKING=POINT\n')
                
                # write data
                for line in lines[1:]:
                    newfile.write("\t".join(line.split()) + '\n')
                
                report_files_tec.append(newfilename)



    ### make report figures
    for report_type,plotTogether in toReport:
        idx = 0
        for together,plotscale in plotTogether:
            idx = idx + 1
            # start with a new frame
            tecplot.new_layout()

            # load data
            loadfile = []
            for file in report_files_tec:
                if report_type in file:
                    loadfile.append(file)

            num_reports = len(loadfile)
            data_report = tecplot.data.load_tecplot(loadfile,read_data_option=tecplot.constant.ReadDataOption.Replace)

            # save the active frame as frame
            frame = tecplot.active_frame()
            # set the width and height of frame
            frame.width = 12; frame.height = 8
            # set plot type to Cartesian 2D and plot on the plot of the current frame
            plot = frame.plot(tecplot.constant.PlotType.XYLine)

            # set the area to be used by the axes
            plot.axes.viewport.left = 7
            plot.axes.viewport.right = 97.5
            plot.axes.viewport.top = 97.5
            plot.axes.viewport.bottom = 7.5

            # execute equation to get years
            tecplot.data.operate.execute_equation('{Year} = {Day}/365.25\n')

            # turn off all default linemaps
            for i in range(plot.num_linemaps):
                plot.linemap(i).show = False

            # create new linemaps that are automatically shown
            for i in range(num_reports):
                for plotmap,plotmaptype,plotmapcolor in together:
                    lmap = plot.add_linemap(name=str(plotmap), zone=data_report.zone(i), x=data_report.variable('Year'), 
                                        y=data_report.variable(plotmap))
                    lmap.line.color = plotmapcolor
                    if plotmaptype != 'line':
                        lmap.symbols.symbol_type = tecplot.constant.SymbolType.Geometry
                        lmap.symbols.size = 0.5
                        lmap.symbols.fill_mode = tecplot.constant.FillMode.UseSpecificColor
                        lmap.symbols.fill_color = plotmapcolor
                        lmap.symbols.symbol().shape = plotmaptype
                        lmap.line.show = False
                        lmap.symbols.show = True
                        plot.show_symbols = True

            ### set axes properties
            ## set the x axis properties
            # label the x axis
            plot.axes.x_axis(0).title.text = 'Time (Years)'
            # use user-defined title text for the title
            plot.axes.x_axis(0).title.title_mode = tecplot.constant.AxisTitleMode.UseText

            ## set the y axis properties
            # label the y axis
            plot.axes.y_axis(0).title.text = report_type
            # use variable name for the title
            plot.axes.y_axis(0).title.title_mode = tecplot.constant.AxisTitleMode.UseVarName
            # move the axis closer to the plot
            plot.axes.y_axis(0).title.offset = 4.5
            
            if plotscale == 'lin':
                # don't use log scale
                plot.axes.y_axis(0).log_scale = False
            elif plotscale == 'log':
                # use log scale
                plot.axes.y_axis(0).log_scale = True

            plot.legend.show = True
            plot.legend.anchor_alignment = tecplot.constant.AnchorAlignment.TopRight
            plot.legend.position = (100,100)

            # fit data to the view
            plot.view.fit()
            
            print('Making report_'+report_type+str(idx)+'.png')
            tecplot.export.save_png(os.path.join(visuals_path,'report_'+report_type+str(idx)+'.png'), width=1920)



### make postProcess figures



if doTimeLonAvg:
    # start with a new frame
    tecplot.new_layout()

    # load longitudeTimeAveraged.plt data
    for file in postProcess_file:
        if 'longitudeTimeAveraged' in file:
            loadfile = file

    data_tLonAvg = tecplot.data.load_tecplot(loadfile,read_data_option=tecplot.constant.ReadDataOption.Replace)


    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 6; frame.height = 8
    # set plot type to Cartesian 2D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian2D)

    # set the area to be used by the axes
    plot.axes.viewport.left = 10
    plot.axes.viewport.right = 97.5
    plot.axes.viewport.top = 97.5
    plot.axes.viewport.bottom = 7.5

    # execute equations to normalize axes
    tecplot.data.operate.execute_equation( \
        '{X} = {X}/' + str(data_tLonAvg.zone(0).values('X').max()) + '\n' \
        '{Z} = {Z}/' + str(data_tLonAvg.zone(0).values('Z').max()) + '\n')

    ### set axes properties
    # Having this as true or false does not seem to change anything
    plot.axes.auto_adjust_ranges = False
    # Required so that Tecplot is not confused about the tick spacing
    plot.axes.y_axis.fit_range()

    ## set the x axis properties
    # x axis variable is X
    plot.axes.x_axis.variable = data_tLonAvg.variable('X')
    # label the x axis 'r/R'
    plot.axes.x_axis.title.text = 'r/R'
    # use user-defined title text for the title
    plot.axes.x_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.x_axis.ticks.auto_spacing = False
    # space the major ticks 0.5 units apart
    plot.axes.x_axis.ticks.spacing = 0.5
    # set the number of minor ticks between major ticks
    plot.axes.x_axis.ticks.minor_num_ticks = 4

    ## set the y axis properties
    # y axis variable is Z
    plot.axes.y_axis.variable = data_tLonAvg.variable('Z')
    # label the y axis 'r/R'
    plot.axes.y_axis.title.text = 'r/R'
    # use user-defined title text for the title
    plot.axes.y_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.y_axis.ticks.auto_spacing = False
    # space the major ticks 0.5 units apart
    plot.axes.y_axis.ticks.spacing = 0.5
    # set the number of minor ticks between major ticks
    plot.axes.y_axis.ticks.minor_num_ticks = 4

    # fit data to the view
    plot.view.fit()

    for varName,varLabel,legendMin,legendMax,levelResolution,resWidth in timeLonAvgVars:

        levelSkip = 2*levelResolution - 1
        numLevels = int(np.log10(legendMax/legendMin)*levelSkip) + 1

        # set the contour variable
        plot.contour(0).variable = data_tLonAvg.variable(varName)
        plot.contour(0).colormap_name = 'Modified Rainbow - Dark ends'
        # set the contour levels
        if isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_to_nice(numLevels)
        elif isinstance(legendMin,str) and not isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(data_tLonAvg.zone(0).values(varName).min),np.log10(legendMax),numLevels))
        elif not isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(legendMin),np.log10(data_tLonAvg.zone(0).values(varName).max),numLevels))
        else:
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(legendMin),np.log10(legendMax),numLevels))

        # set the legend
        plot.contour(0).legend.show = True
        plot.contour(0).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleCenter
        plot.contour(0).legend.position = (85,54)
        plot.contour(0).legend.header.text_type = tecplot.constant.TextType.LaTeX
        plot.contour(0).legend.header.use_custom_text = True
        plot.contour(0).legend.header.custom_text = varLabel
        plot.contour(0).legend.row_spacing = 5.5
        plot.contour(0).legend.label_step = levelSkip

        # remove the shading (shown only when there is no contour)
        plot.show_shade = False
        # show the contour
        plot.show_contour = True

        print('Making tLonAvg_'+varName+'.png')
        tecplot.export.save_png(os.path.join(visuals_path,'tLonAvg_'+varName+'.png'), width=resWidth)



if doButterfly:
    # reset the frame
    tecplot.new_layout()

    # load butterfly.plt data
    for file in postProcess_file:
        if 'butterfly' in file:
            loadfile = file

    data_butterfly = tecplot.data.load_tecplot(loadfile,read_data_option=tecplot.constant.ReadDataOption.Replace)

    # extract the scaling for the time and the latitude
    timeScale = data_butterfly.zone(0).name.split('/',1)[1].split('(',1)[1].split(' ',1)
    latScale = timeScale[1].split('/',1)[1].split('(',1)[1].split(' ',1)[0]

    timeScale = float(timeScale[0])
    latScale = float(latScale)

    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 12; frame.height = 8
    # set plot type to Cartesian 3D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian3D)

    # extract the desired slices
    for i in range(len(butterflyVars)):
        radslice = butterflyVars[i][5]
        tecplot.data.extract.extract_slice(
            origin=(0,0,radslice),
            normal=(0,0,1))

    # change the plot type to 2D
    frame.plot_type = tecplot.constant.PlotType.Cartesian2D
    # redefine the plot variable
    plot = frame.plot()

    # set the area to be used by the axes
    plot.axes.viewport.left = 7
    plot.axes.viewport.right = 90
    plot.axes.viewport.top = 97.5
    plot.axes.viewport.bottom = 7.5

    # execute equations to normalize axes
    tecplot.data.operate.execute_equation( \
        '{X} = {X}*' + str(timeScale/365.25) + '\n' \
        '{Y} = {Y}*' + str(latScale) + '\n')

    ### set axes properties
    # Having this as true or false does not seem to change anything
    plot.axes.auto_adjust_ranges = False
    # fit the x range to the plot area
    plot.axes.x_axis.fit_range()

    ## set the x axis properties
    # x axis variable is X
    plot.axes.x_axis.variable = data_butterfly.variable('X')
    # label the x axis 'Time (Years)'
    plot.axes.x_axis.title.text = 'Time (Years)'
    # use user-defined title text for the title
    plot.axes.x_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.x_axis.ticks.auto_spacing = False
    # space the major ticks 3 units apart
    plot.axes.x_axis.ticks.spacing = 3
    # set the number of minor ticks between major ticks
    plot.axes.x_axis.ticks.minor_num_ticks = 2

    ## set the y axis properties
    # y axis variable is Y
    plot.axes.y_axis.variable = data_butterfly.variable('Y')
    # label the y axis 'Latitude (Degrees)'
    plot.axes.y_axis.title.text = 'Latitude (Degrees)'
    # use user-defined title text for the title
    plot.axes.y_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # move the axis closer to the plot
    plot.axes.y_axis.title.offset = 4.5
    # do not auto space the ticks
    plot.axes.y_axis.ticks.auto_spacing = False
    # first major tick mark goes at -90
    plot.axes.y_axis.ticks.spacing_anchor = -90
    # space the major ticks 30 units apart
    plot.axes.y_axis.ticks.spacing = 30
    # set the number of minor ticks between major ticks
    plot.axes.y_axis.ticks.minor_num_ticks = 2

    # xy scaling ratio, set to fill the 2D area
    xrange = round(data_butterfly.zone(0).values("X").max()) - data_butterfly.zone(0).values("X").min()    # remove the rounding to fill the area exactly
    yrange = data_butterfly.zone(0).values("Y").max() - data_butterfly.zone(0).values("Y").min()
    graphWidth = (plot.axes.viewport.right - plot.axes.viewport.left) * frame.width * 0.01
    graphHeight = (plot.axes.viewport.top - plot.axes.viewport.bottom) * frame.height * 0.01
    plot.axes.xy_ratio = yrange/xrange * graphWidth/graphHeight

    # fit data to the view
    plot.view.fit()


    for varName,varLabel,legendMin,legendMax,numLevels,sliceRad,resWidth in butterflyVars:

        # hide all zones
        for i in range(data_butterfly.num_zones):
            plot.fieldmap(data_butterfly.zone(i)).show = False
        # show the zone that matches sliceRad
        plot.fieldmap(data_butterfly.zone("Slice: Z="+str(sliceRad))).show = True

        # set the contour variable
        plot.contour(0).variable = data_butterfly.variable(varName)
        plot.contour(0).colormap_name = 'Modified Rainbow - Dark ends'
        # set the contour levels
        if isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_to_nice(numLevels)
        elif isinstance(legendMin,str) and not isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.linspace(data_butterfly.zone(0).values(varName).min,legendMax,numLevels))
        elif not isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.linspace(legendMin,data_butterfly.zone(0).values(varName).max,numLevels))
        else:
            plot.contour(0).levels.reset_levels(np.linspace(legendMin,legendMax,numLevels))

        # set the legend
        plot.contour(0).legend.show = True
        plot.contour(0).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleCenter
        plot.contour(0).legend.position = (95,54)
        plot.contour(0).legend.header.text_type = tecplot.constant.TextType.LaTeX
        plot.contour(0).legend.header.use_custom_text = True
        plot.contour(0).legend.header.custom_text = varLabel


        # remove the shading (shown only when there is no contour)
        plot.show_shade = False
        # show the contour
        plot.show_contour = True

        print('Making butterfly_'+varName+'_R'+str(sliceRad)+'.png')
        tecplot.export.save_png(os.path.join(visuals_path,'butterfly_'+varName+'_R'+str(sliceRad)+'.png'), width=resWidth)



if doRadAvg:
    # reset the frame
    tecplot.new_layout()

    # load radialAveraged.plt data
    for file in postProcess_file:
        if 'radialAveraged' in file:
            loadfile = file

    data_radAvg = tecplot.data.load_tecplot(loadfile,read_data_option=tecplot.constant.ReadDataOption.Replace)

    # extract the scaling for the time
    timeScale = data_radAvg.zone(0).name.split('/',1)[1].split('(',1)[1].split(' ',1)
    timeScale = float(timeScale[0])

    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 12; frame.height = 8
    # set plot type to Cartesian 2D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian2D)

    # set the area to be used by the axes
    plot.axes.viewport.left = 7
    plot.axes.viewport.right = 90
    plot.axes.viewport.top = 97.5
    plot.axes.viewport.bottom = 7.5

    # execute equations to normalize axes
    tecplot.data.operate.execute_equation( \
        '{X} = {X}*' + str(timeScale/365.25) + '\n')

    ### set axes properties
    # Having this as true or false does not seem to change anything
    plot.axes.auto_adjust_ranges = False
    # fit the x range to the plot area
    plot.axes.x_axis.fit_range()

    ## set the x axis properties
    # x axis variable is X
    plot.axes.x_axis.variable = data_radAvg.variable('X')
    # label the x axis 'Time (Years)'
    plot.axes.x_axis.title.text = 'Time (Years)'
    # use user-defined title text for the title
    plot.axes.x_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.x_axis.ticks.auto_spacing = False
    # space the major ticks 3 units apart
    plot.axes.x_axis.ticks.spacing = 3
    # set the number of minor ticks between major ticks
    plot.axes.x_axis.ticks.minor_num_ticks = 2

    ## set the y axis properties
    # y axis variable is Y
    plot.axes.y_axis.variable = data_radAvg.variable('Y')
    # label the y axis 'Longitude (Degrees)'
    plot.axes.y_axis.title.text = 'r/R'
    # use user-defined title text for the title
    plot.axes.y_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # move the axis closer to the plot
    plot.axes.y_axis.title.offset = 4.5
    # do not auto space the ticks
    plot.axes.y_axis.ticks.auto_spacing = False
    # first major tick mark goes at .7
    plot.axes.y_axis.ticks.spacing_anchor = .7
    # space the major ticks .1 units apart
    plot.axes.y_axis.ticks.spacing = .1
    # set the number of minor ticks between major ticks
    plot.axes.y_axis.ticks.minor_num_ticks = 4

    # xy scaling ratio, set to fill the 2D area
    xrange = round(data_radAvg.zone(0).values("X").max()) - data_radAvg.zone(0).values("X").min()    # remove the rounding to fill the area exactly
    yrange = data_radAvg.zone(0).values("Y").max() - data_radAvg.zone(0).values("Y").min()
    graphWidth = (plot.axes.viewport.right - plot.axes.viewport.left) * frame.width * 0.01
    graphHeight = (plot.axes.viewport.top - plot.axes.viewport.bottom) * frame.height * 0.01
    plot.axes.xy_ratio = yrange/xrange * graphWidth/graphHeight

    # fit data to the view
    plot.view.fit()


    # show the zone
    plot.fieldmap(data_radAvg.zone(0)).show = True

    for varName,varLabel,legendMin,legendMax,levelResolution,resWidth in radAvgVars:

        levelSkip = 2*levelResolution - 1
        numLevels = int(np.log10(legendMax/legendMin)*levelSkip) + 1

        # set the contour variable
        plot.contour(0).variable = data_radAvg.variable(varName)
        plot.contour(0).colormap_name = 'Modified Rainbow - Dark ends'
        # set the contour levels
        if isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_to_nice(numLevels)
        elif isinstance(legendMin,str) and not isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(data_radAvg.zone(0).values(varName).min),np.log10(legendMax),numLevels))
        elif not isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(legendMin),np.log10(data_radAvg.zone(0).values(varName).max),numLevels))
        else:
            plot.contour(0).levels.reset_levels(np.logspace(np.log10(legendMin),np.log10(legendMax),numLevels))

        # set the legend
        plot.contour(0).legend.show = True
        plot.contour(0).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleCenter
        plot.contour(0).legend.position = (95,54)
        plot.contour(0).legend.header.text_type = tecplot.constant.TextType.LaTeX
        plot.contour(0).legend.header.use_custom_text = True
        plot.contour(0).legend.header.custom_text = varLabel
        plot.contour(0).legend.row_spacing = 5.5
        plot.contour(0).legend.label_step = levelSkip


        # remove the shading (shown only when there is no contour)
        plot.show_shade = False
        # show the contour
        plot.show_contour = True

        print('Making radAvg_'+varName+'.png')
        tecplot.export.save_png(os.path.join(visuals_path,'radAvg_'+varName+'.png'), width=resWidth)



if doLonAvgVids:
    # clear data and start with a new frame
    tecplot.new_layout()

    # load the lonAvg data
    data_lonAvg = tecplot.data.load_tecplot(lonAvg_files,read_data_option=tecplot.constant.ReadDataOption.Replace)

    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 6; frame.height = 8
    # add the solution time to the frame    NAS does not have latex on lfe head nodes, but it does have latex on pbspl4 head node. For now, just use text instead to be safe. UPDATE: latex command is in the pkgsrc module.
    frame.add_text(text='Day: &(SOLUTIONTIME%.5G)',position=(85,93),size_units=tecplot.constant.Units.Frame,size=3,anchor=tecplot.constant.TextAnchor.MidCenter,bold=False)
    # set plot type to Cartesian 2D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian2D)

    # set the area to be used by the axes
    plot.axes.viewport.left = 10
    plot.axes.viewport.right = 97.5
    plot.axes.viewport.top = 97.5
    plot.axes.viewport.bottom = 7.5

    # execute equations to normalize axes
    tecplot.data.operate.execute_equation( \
        '{X} = {X}/' + str(data_lonAvg.zone(0).values('X').max()) + '\n' \
        '{Z} = {Z}/' + str(data_lonAvg.zone(0).values('Z').max()) + '\n')

    ### set axes properties
    # Having this as true or false does not seem to change anything
    plot.axes.auto_adjust_ranges = False
    # Required so that Tecplot is not confused about the tick spacing
    plot.axes.y_axis.fit_range()

    ## set the x axis properties
    # x axis variable is X
    plot.axes.x_axis.variable = data_lonAvg.variable('X')
    # label the x axis 'r/R'
    plot.axes.x_axis.title.text = 'r/R'
    # use user-defined title text for the title
    plot.axes.x_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.x_axis.ticks.auto_spacing = False
    # space the major ticks 0.5 units apart
    plot.axes.x_axis.ticks.spacing = 0.5
    # set the number of minor ticks between major ticks
    plot.axes.x_axis.ticks.minor_num_ticks = 4

    ## set the y axis properties
    # y axis variable is Z
    plot.axes.y_axis.variable = data_lonAvg.variable('Z')
    # label the y axis 'r/R'
    plot.axes.y_axis.title.text = 'r/R'
    # use user-defined title text for the title
    plot.axes.y_axis.title.title_mode = tecplot.constant.AxisTitleMode.UseText
    # do not auto space the ticks
    plot.axes.y_axis.ticks.auto_spacing = False
    # space the major ticks 0.5 units apart
    plot.axes.y_axis.ticks.spacing = 0.5
    # set the number of minor ticks between major ticks
    plot.axes.y_axis.ticks.minor_num_ticks = 4

    # fit data to the view
    plot.view.fit()

    for varName,varLabel,legendMin,legendMax,numLevels,resWidth in vidVars:
        # set the contour variable
        plot.contour(0).variable = data_lonAvg.variable(varName)
        plot.contour(0).colormap_name = 'Modified Rainbow - Dark ends'
        # set the contour levels
        if isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_to_nice(numLevels)
        elif isinstance(legendMin,str) and not isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.linspace(data_lonAvg.zone(0).values(varName).min,legendMax,numLevels))
        elif not isinstance(legendMin,str) and isinstance(legendMax,str):
            plot.contour(0).levels.reset_levels(np.linspace(legendMin,data_lonAvg.zone(0).values(varName).max,numLevels))
        else:
            plot.contour(0).levels.reset_levels(np.linspace(legendMin,legendMax,numLevels))

        # set the legend
        plot.contour(0).legend.show = True
        plot.contour(0).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleCenter
        plot.contour(0).legend.position = (85,54)
        plot.contour(0).legend.header.text_type = tecplot.constant.TextType.LaTeX
        plot.contour(0).legend.header.use_custom_text = True
        plot.contour(0).legend.header.custom_text = varLabel

        # Changing solution time:
        #   A list of possible solution times is returned by:
        #       plot.solution_times
        #   The current solution time is set by:
        #       plot.solution_time = <a float from plot.solution_times>
        #   TThe current solution time can be stepped forward once using:
        #       plot.solution_timestep += 1     This command sets the solution time by zone number, not the float storing the solution time

        # remove the shading (shown only when there is no contour)
        plot.show_shade = False
        # show the contour
        plot.show_contour = True

        # print('Making lonAvg_'+varName+'.png')
        # tecplot.export.save_png('lonAvg_'+varName+'.png', width=960)

        if vid_mp4:
            print('Making lonAvg_vid_'+varName+'.mp4')
            tecplot.export.save_time_animation_mpeg4(os.path.join(visuals_path,'lonAvg_vid_'+varName+'.mp4'),width=resWidth,animation_speed=12,region=tecplot.constant.ExportRegion.CurrentFrame)

        if vid_png:
            print('Making lonAvg_vid_'+varName+'.png frames')
            tecplot.export.save_time_animation_png(os.path.join(visuals_path,'2DFrames',varName,'lonAvg_vid_'+varName+'.png'),width=resWidth,region=tecplot.constant.ExportRegion.CurrentFrame)

        # print('Making lonAvg_'+varName+'.png')
        # tecplot.export.save_png('lonAvg_'+varName+'.png', width=960)



if do3D:
    # clear data and start with a new frame
    tecplot.new_layout()

    # load the 3D data
    data_3D = tecplot.data.load_tecplot(TEC_files,read_data_option=tecplot.constant.ReadDataOption.Replace)

    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 12; frame.height = 8
    # add the solution time to the frame    NAS does not have latex on lfe head nodes, but it does have latex on pbspl4 head node. For now, just use text instead to be safe. UPDATE: latex command is in the pkgsrc module.
    text_solutionTime = frame.add_text(text='Day: &(SOLUTIONTIME%.5G)',position=(1,90),size_units=tecplot.constant.Units.Frame,size=3,anchor=tecplot.constant.TextAnchor.MidLeft,bold=False)
    # add the LaTeX text string to the frame
    text_extraInfo = frame.add_latex(text=r'$B_r$ at Photosphere',position=(1,95),size_units=tecplot.constant.Units.Frame,size=3,anchor=tecplot.constant.TextAnchor.MidLeft)
    
    # set plot type to Cartesian 3D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian3D)

    if not previous_3D_data_exists:
        # execute equations to get spherical values and Mollweide
        print("\nCalculating Additional Variables for 3D Post-Processing")
        tecplot.data.operate.execute_equation( \
            '{Br} = ({Bx}*{X}+{By}*{Y}+{Bz}*{Z})/sqrt({X}**2 + {Y}**2 + {Z}**2)\n' \
            '{Bt} = (({X}*{Bx} + {Y}*{By})*{Z} - ({X}**2 + {Y}**2)*{Bz})/(sqrt({X}**2 + {Y}**2 + {Z}**2)*sqrt({X}**2 + {Y}**2))\n' \
            '{Bp} = (-{Y}*{Bx} + {X}*{By})/sqrt({X}**2 + {Y}**2)\n' \
            '{sBrBt} = sqrt({Br}**2 + {Bt}**2)\n' \
            '{Vr} = ({U}*{X}+{V}*{Y}+{W}*{Z})/sqrt({X}**2 + {Y}**2 + {Z}**2)\n' \
            '{Vt} = (({X}*{U} + {Y}*{V})*{Z} - ({X}**2 + {Y}**2)*{W})/(sqrt({X}**2 + {Y}**2 + {Z}**2)*sqrt({X}**2 + {Y}**2))\n' \
            '{Vp} = (-{Y}*{U} + {X}*{V})/sqrt({X}**2 + {Y}**2)\n' \
            '{Ra} = sqrt({X}**2+{Y}**2+{Z}**2)\n' \
            '{r/R}={Ra}/695.7e8\n' \
            '{circR} = sqrt({X}**2 + {Y}**2)\n' \
            '{latitude} = ATAN2({Z},{circR})\n' \
            '{longitude} = ATAN2({Y},{X})\n' \
            '{ind} = if({longitude}<-3.13,1,if({longitude}>3.13,1,0))\n' \
            '{theta} = {latitude}\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{theta} = {theta} - (2*{theta}+sin(2*{theta})-3.14159265359*sin({latitude}))/(4*(cos({theta}))**2)\n' \
            '{Xm} = {Ra}*2*sqrt(2)/3.14159265359 * {longitude}*cos({theta})\n' \
            '{Ym} = {Ra}*sqrt(2)*sin({theta})')
        print("Finished Calculating Additional Variables\n")

        print("Saving Data With Additional Variables as ./TEC_additionalVariables.plt")
        tecplot.data.save_tecplot_plt('TEC_additionalVariables.plt',include_text=False,include_geom=False,include_data_share_linkage=True,associate_with_layout=False)
        print("Finished Saving Data With Additional Variables\n")

    if doIsosurfaces:
        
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

        # No value blanking
        plot.value_blanking.active = False

        # fit data to the view
        plot.view.fit()
        print(f"\nView Originally: psi: {round(plot.view.psi)}, theta: {round(plot.view.theta)}, alpha: {round(plot.view.alpha)}")
        plot.view.rotate_to_angles(60,240,0)
        print(f"View Rotated To: psi: {round(plot.view.psi)}, theta: {round(plot.view.theta)}, alpha: {round(plot.view.alpha)}\n")
        plot.view.center()
        plot.view.fit()

        for innerIsoRad,varName,contName,contLabel,supplementalText,isoLevels,legendMin,legendMax,numLevels,resWidth in isosurfaceVars:
            
            # contour(0) will be the definition for the base radius isosurface
            plot.contour(0).variable = data_3D.variable('r/R')
            plot.contour(0).colormap_name = 'GrayScale'
            plot.contour(0).levels.reset_levels([0.5,0.8])

            # contour(1) will be the definition for the desired isosurface
            plot.contour(1).variable = data_3D.variable(varName)

            # contour(2) will be the colormap for the desired isosurface
            plot.contour(2).variable = data_3D.variable(contName)
            plot.contour(2).colormap_name = 'Modified Rainbow - Dark ends'

            # set the contour levels for the isosurface variable
            plot.contour(1).levels.reset_levels(isoLevels)

            # set the contour levels for the contour variable
            if isinstance(legendMin,str) and isinstance(legendMax,str):
                plot.contour(2).levels.reset_to_nice(numLevels)
            elif isinstance(legendMin,str) and not isinstance(legendMax,str):
                plot.contour(2).levels.reset_levels(np.linspace(data_3D.zone(0).values(varName).min,legendMax,numLevels))
            elif not isinstance(legendMin,str) and isinstance(legendMax,str):
                plot.contour(2).levels.reset_levels(np.linspace(legendMin,data_3D.zone(0).values(varName).max,numLevels))
            else:
                plot.contour(2).levels.reset_levels(np.linspace(legendMin,legendMax,numLevels))

            # show the background isosurface at the designated radius
            plot.isosurface(0).show = True
            plot.isosurface(0).definition_contour_group = plot.contour(0)
            plot.isosurface(0).isosurface_selection = tecplot.constant.IsoSurfaceSelection.OneSpecificValue
            plot.isosurface(0).isosurface_values = innerIsoRad
            plot.isosurface(0).contour.show = True
            plot.isosurface(0).contour.flood_contour_group = plot.contour(0)
            plot.isosurface(0).contour.contour_type = tecplot.constant.ContourType.Flood

            # show the defined isosurface
            plot.isosurface(1).show = True
            plot.isosurface(1).definition_contour_group = plot.contour(1)
            plot.isosurface(1).isosurface_selection = tecplot.constant.IsoSurfaceSelection.AllContourLevels
            plot.isosurface(1).contour.show = True
            plot.isosurface(1).contour.flood_contour_group = plot.contour(2)
            plot.isosurface(1).contour.contour_type = tecplot.constant.ContourType.Flood

            # set the supplemental text
            text_extraInfo.text_string = supplementalText

            # hide the first two legends
            plot.contour(0).legend.show = False
            plot.contour(1).legend.show = False
            # show the contour legend
            plot.contour(2).legend.show = True
            # set the legend to be vertical
            plot.contour(2).legend.vertical = True
            # position the legend at the middle-right of the frame
            plot.contour(2).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleRight
            plot.contour(2).legend.position = (99,50)
            # set the legend label to the varLabel text
            plot.contour(2).legend.header.text_type = tecplot.constant.TextType.LaTeX
            plot.contour(2).legend.header.use_custom_text = True
            plot.contour(2).legend.header.custom_text = contLabel

            # Changing solution time:
            #   A list of possible solution times is returned by:
            #       plot.solution_times
            #   The current solution time is set by:
            #       plot.solution_time = <a float from plot.solution_times>
            #   TThe current solution time can be stepped forward once using:
            #       plot.solution_timestep += 1     This command sets the solution time by zone number, not the float storing the solution time

            plot.show_shade = False
            plot.show_contour = False
            plot.show_slices = False
            plot.show_isosurfaces = True

            # tecplot.export.save_png(os.path.join(visuals_path,'isosurface.png'), width=1920)

            if vid_mp4:
                print('Making isosurface_vid_'+varName+'.mp4')
                tecplot.export.save_time_animation_mpeg4(os.path.join(visuals_path,'isosurface_vid_'+varName+'.mp4'),width=resWidth,animation_speed=12,region=tecplot.constant.ExportRegion.CurrentFrame)

            if vid_png:
                print('Making isosurface_vid_'+varName+'.png frames')
                tecplot.export.save_time_animation_png(os.path.join(visuals_path,'3DFrames','isosurface_'+varName,'isosurface_vid_'+varName+'.mp4'),width=resWidth,region=tecplot.constant.ExportRegion.CurrentFrame)



    if doMollweide:

        ### set axes properties

        ## set the x axis properties
        # x axis variable is Xm
        plot.axes.x_axis.variable = data_3D.variable('Xm')

        ## set the y axis properties
        # y axis variable is Ym
        plot.axes.y_axis.variable = data_3D.variable('Ym')

        ## set the y axis properties
        # z axis variable is r/R
        plot.axes.z_axis.variable = data_3D.variable('r/R')

        # Do variable blanking to make Mollweide look correct
        plot.value_blanking.active = True
        plot.value_blanking.cell_mode = tecplot.constant.ValueBlankCellMode.AnyCorner
        constraint = plot.value_blanking.constraint(0)
        constraint.compare_by = tecplot.constant.ConstraintOp2Mode.UseConstant
        constraint.comparison_operator = tecplot.constant.RelOp.NotEqualTo
        constraint.comparison_value = 0
        constraint.variable = frame.dataset.variable('ind')
        constraint.active = True

        # fit data to the view
        plot.view.fit()
        print(f"\nView Originally: psi: {round(plot.view.psi)}, theta: {round(plot.view.theta)}, alpha: {round(plot.view.alpha)}")
        plot.view.rotate_to_angles(0,0,0)
        print(f"View Rotated To: psi: {round(plot.view.psi)}, theta: {round(plot.view.theta)}, alpha: {round(plot.view.alpha)}\n")
        plot.view.center()
        plot.view.fit()

        for varName,varLabel,supplementalText,sliceAt,legendMin,legendMax,numLevels,resWidth in mollweideVars:
            # set the contour variable
            plot.contour(0).variable = data_3D.variable(varName)
            plot.contour(0).colormap_name = 'Modified Rainbow - Dark ends'

            # set the supplemental text
            text_extraInfo.text_string = supplementalText

            # set the contour levels
            if isinstance(legendMin,str) and isinstance(legendMax,str):
                plot.contour(0).levels.reset_to_nice(numLevels)
            elif isinstance(legendMin,str) and not isinstance(legendMax,str):
                plot.contour(0).levels.reset_levels(np.linspace(data_3D.zone(0).values(varName).min,legendMax,numLevels))
            elif not isinstance(legendMin,str) and isinstance(legendMax,str):
                plot.contour(0).levels.reset_levels(np.linspace(legendMin,data_3D.zone(0).values(varName).max,numLevels))
            else:
                plot.contour(0).levels.reset_levels(np.linspace(legendMin,legendMax,numLevels))

            # show the legend
            plot.contour(0).legend.show = True
            # set the legend to be horizontal
            plot.contour(0).legend.vertical = False
            # position the legend at the bottom-center of the frame
            plot.contour(0).legend.anchor_alignment = tecplot.constant.AnchorAlignment.MiddleCenter
            plot.contour(0).legend.position = (50,5)
            # set the legend label to the varLabel text
            plot.contour(0).legend.header.text_type = tecplot.constant.TextType.LaTeX
            plot.contour(0).legend.header.use_custom_text = True
            plot.contour(0).legend.header.custom_text = varLabel

            # Changing solution time:
            #   A list of possible solution times is returned by:
            #       plot.solution_times
            #   The current solution time is set by:
            #       plot.solution_time = <a float from plot.solution_times>
            #   TThe current solution time can be stepped forward once using:
            #       plot.solution_timestep += 1     This command sets the solution time by zone number, not the float storing the solution time

            # show the desired slice
            plt_slice = plot.slice(0)

            plt_slice.show_primary_slice = True
            plt_slice.orientation = tecplot.constant.SliceSurface.ZPlanes
            plt_slice.origin = (0, 0, sliceAt)

            plot.show_shade = False
            plot.show_contour = False
            plot.show_slices = True
            plot.show_isosurfaces = False

            
            # tecplot.export.save_png(os.path.join(visuals_path,'mollweide.png'), width=1920)

            if vid_mp4:
                print('Making mollweide_vid_'+varName+'_'+str(sliceAt)+'.mp4')
                tecplot.export.save_time_animation_mpeg4(os.path.join(visuals_path,'mollweide_vid_'+varName+'_'+str(sliceAt)+'.mp4'),width=resWidth,animation_speed=12,region=tecplot.constant.ExportRegion.CurrentFrame)

            if vid_png:
                print('Making mollweide_vid_'+varName+'_'+str(sliceAt)+'.png frames')
                tecplot.export.save_time_animation_png(os.path.join(visuals_path,'3DFrames','mollweide_'+varName+'_'+str(sliceAt),'mollweide_vid_'+varName+'_'+str(sliceAt)+'.mp4'),width=resWidth,region=tecplot.constant.ExportRegion.CurrentFrame)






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
new_TEC_path = os.path.join(os.getcwd(),'new_TEC')
if (os.path.exists(new_TEC_path)):
    new_TEC_contents = os.listdir(new_TEC_path)
    
    new_TEC_files = []
    for file in new_TEC_contents:
        if '.plt' in file:
            new_TEC_files.append(os.path.join(new_TEC_path,file))
else:
    os.makedirs(new_TEC_path, exist_ok=True)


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

TEC_files = []
for file in TEC_contents:
    if '.plt' in file:
        TEC_files.append(os.path.join(TEC_path,file))


# now we want to open each tec file individually
i = 0
for file in TEC_files:
    i = i + 1
    new_file_name = file.split(os.sep)[-1]
    new_file_name = os.path.join(new_TEC_path, new_file_name)

    if new_file_name in new_TEC_files:
        # then the file has already been calculated
        continue # skip the current loop iteration
    
    # clear data and start with a new frame
    tecplot.new_layout()

    # load the data
    TEC_file = tecplot.data.load_tecplot(file,read_data_option=tecplot.constant.ReadDataOption.Replace)

    # save the active frame as frame
    frame = tecplot.active_frame()
    # set the width and height of frame
    frame.width = 12; frame.height = 8

    # set plot type to Cartesian 3D and plot on the plot of the current frame
    plot = frame.plot(tecplot.constant.PlotType.Cartesian3D)

    print(f"File #{i}")
    # execute equations to get current density
    print("\tCalculating Current Density")
    tecplot.data.operate.execute_equation( \
        '{Jx} = ddy({Bz}) - ddz({By})\n' \
        '{Jy} = ddz({Bx}) - ddx({Bz})\n' \
        '{Jz} = ddx({By}) - ddy({Bx})\n')
    print("\tFinished Calculating Current Density")

    print(f"\tSaving File #{i}")
    tecplot.data.save_tecplot_plt(new_file_name,include_text=False,include_geom=False,version=tecplot.constant.BinaryFileVersion.Tecplot2008)
    print(f"\tFinished Saving File #{i}")

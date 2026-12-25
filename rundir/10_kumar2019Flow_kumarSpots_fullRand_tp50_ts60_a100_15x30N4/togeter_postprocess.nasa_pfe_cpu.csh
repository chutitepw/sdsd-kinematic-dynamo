#PBS -S /bin/csh
#PBS -N NAS_sdsd_postProcess
#PBS -q normal
#PBS -m bea
#PBS -j oe
#PBS -l walltime=06:00:00
#PBS -l select=1:ncpus=1:mpiprocs=1:model=sky_ele:mem=128G
#PBS -l place=scatter:excl

## above 1 node, 1 core per node, and 1 MPI process per core, use skylake electra cpus

echo

## go to the working directory
cd $PBS_O_WORKDIR
echo "move to : " `pwd`
echo

module load nvhpc-nompi

echo
echo "Modules: "
module list

echo "Start making Tecplot files using Fortran: " `date`
echo "Start making Tecplot files using Fortran: " `date` > start_fortpp.out

./postProcess-sky_ele.exe '-ravg:rlvls=19*3 -lonavg:rlvls=19*3 -lonavg:tlvls=39*3 -minmax=2' >& ./fortpp.out

echo "Finished making Tecplot files using Fortran: " `date`
echo "Finished making Tecplot files using Fortran: " `date` > done_fortpp.out



module purge

module load tecplot
module load pkgsrc

echo
echo "Modules: "
module list

echo
echo "Activate Python environment: "
source /nobackup/rhankey/virtual_environments/python_tecplot/bin/activate.csh
which python 

echo "Start Tecplot plotting: " `date`
echo "Start Tecplot plotting: " `date` > start_pytecplot.out

/nasa/tecplot/2023r2/360ex_2023r2/bin/tec360-env --osmesa -- python -u ./pytecplot_SDSD_makePostprocessPictures.py >& ./PTterminal.out

echo "Finished Tecplot plotting: " `date`
echo "Finished Tecplot plotting: " `date` > done_pytecplot.out

## end of this file

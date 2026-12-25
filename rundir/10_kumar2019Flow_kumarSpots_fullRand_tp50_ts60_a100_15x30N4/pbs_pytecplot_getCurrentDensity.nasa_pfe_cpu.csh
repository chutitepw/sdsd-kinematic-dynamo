#PBS -S /bin/csh
#PBS -N NAS_sdsd_calcCurrentDensity
#PBS -q normal
#PBS -m bea
#PBS -j oe
#PBS -l walltime=06:00:00
#PBS -l select=1:ncpus=1:mpiprocs=1:model=sky_ele:mem=128G
#PBS -l place=scatter:excl

## above 1 node, 1 core per node, and 1 MPI process per core, use skylake electra cpus

## check if right ones are loaded:

module load tecplot
module load pkgsrc

echo
echo "Modules: "
module list

echo
echo "Activate Python environment: "
source /nobackup/rhankey/virtual_environments/python_tecplot/bin/activate.csh
which python 



# setenv MPI_DSM_DISTRIBUTE 0
# setenv KMP_AFFINITY disabled

## another tweak. Two lines below help solve issues often, but not always.
# unlimit
# setenv KMP_STACKSIZE 16M

## go to the working directory
cd $PBS_O_WORKDIR
echo "move to : " `pwd`

## do things if any to do before main task 
echo "start : " `date`
echo "start : " `date` > start_pytecplot.out

/nasa/tecplot/2023r2/360ex_2023r2/bin/tec360-env --osmesa -- python -u ./pytecplot_SDSD_calcCurrentDensity.py >& ./PTterminal.out

echo "done! : " `date`
echo "done! : " `date` > done_pytecplot.out

## end of this file

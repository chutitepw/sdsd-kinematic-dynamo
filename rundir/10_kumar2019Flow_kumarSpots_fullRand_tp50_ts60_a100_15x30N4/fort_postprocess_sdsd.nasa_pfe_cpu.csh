#PBS -S /bin/csh
#PBS -N NAS_sdsd_postProcess
#PBS -q normal
#PBS -m bea
#PBS -j oe
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=1:mpiprocs=1:model=sky_ele:mem=128G
#PBS -l place=scatter:excl

## above 1 node, 1 core per node, and 1 MPI process per core, use skylake electra cpus

## check if right ones are loaded:

module load nvhpc-nompi
# module load mpi-hpe

module list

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
echo "start : " `date` > PPstart.out

./postProcess-sky_ele-currentHelicity.exe '-ravg:rlvls=19*3 -lonavg:rlvls=19*3 -lonavg:tlvls=39*3' >& ./postprocess.out

echo "done! : " `date`
echo "done! : " `date` > PPdone.out

## end of this file

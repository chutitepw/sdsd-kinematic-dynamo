#PBS -S /bin/csh
#PBS -N NAS_sdsd_20x40N3_kumar2019
#PBS -q gpu_normal
#PBS -m bea
#PBS -j oe
#PBS -l walltime=24:00:00
#PBS -l select=4:ncpus=4:ngpus=4:mpiprocs=4:model=mil_a100:mem=96G
#PBS -l place=scatter:excl

## above 2 nodes, 4 cores per node, and 1 MPI process per core, use skylake gpus

## check if right ones are loaded:

module load nvhpc-nompi
module load mpi-hpe

module list

## allow mpi to see cuda devices?
setenv MPI_USE_CUDA 1

## allow multiple GPUs to be used
setenv CUDA_VISIBLE_DEVICES 0,1,2,3		# using 4 gpus per node

nvaccelinfo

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
echo "start : " `date` > start.out

mpiexec -np 16 ./sdsd-kumar2019-a100 >& ./sim.out

echo "done! : " `date`
echo "done! : " `date` > done.out
## do things if any to do after main taks.

echo "all done! : " `date`

## end of this file

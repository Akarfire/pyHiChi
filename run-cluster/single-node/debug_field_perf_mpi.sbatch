#!/bin/bash
#SBATCH -J fdtd_single_node_mpi
#SBATCH -t 02:00:00
#SBATCH -o logs/perf_%j.out
#SBATCH -e logs/perf_%j.err
#SBATCH -N 1

thread_num=${1:-1}

echo "=== Job parameters ==="
echo "Job ID:            ${SLURM_JOB_ID}"
echo "Nodes (-N):        ${SLURM_JOB_NUM_NODES} (requested: 1)"
echo "MPI tasks (-n):    ${SLURM_NTASKS}"
echo "Tasks per node:    ${SLURM_NTASKS_PER_NODE:-<not set>}"
echo "OMP threads/task:  ${thread_num}"
echo "Total cores used:  $(( SLURM_NTASKS * thread_num ))"
echo "======================="

export OMP_NUM_THREADS=$thread_num

# Intel MPI pinning: each rank gets a domain of size OMP_NUM_THREADS
export I_MPI_PIN=1
export I_MPI_PIN_DOMAIN=omp

# OpenMP threads pinned within the domain
export OMP_PROC_BIND=true
export OMP_PLACES=cores

I_MPI_DEBUG=4 srun ../../build/unix_makefiles/src/MPI_PerformanceTests/mpi_perf_tests \
    --grid-longitudinal 512 --grid-transverse 512 --split-mode uniform \
    --log-file "intel_bind_log_mpi${SLURM_NTASKS}_omp${thread_num}_${SLURM_JOB_ID}.log"

unset OMP_NUM_THREADS
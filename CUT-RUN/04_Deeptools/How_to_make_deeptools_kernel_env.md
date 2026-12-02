NOTE: the paths below are the OLD scratch location. The scripts use /projects/c832500103@colostate.edu/conda_envs/deeptools_kernel_v2; build it there on a compute node (sbatch --wrap) and see CUT-RUN/envs/deeptools_kernel_v2.full.yml for the frozen versions.
# Remove the Env
conda env remove -p /scratch/alpine/.colostate.edu/c832500103/conda_envs/deeptools_kernel_v2

# Make the new Env
conda create -p /scratch/alpine/.colostate.edu/c832500103/conda_envs/deeptools_kernel_v2 \
    -c bioconda -c conda-forge \
    python=3.10 deeptools -y

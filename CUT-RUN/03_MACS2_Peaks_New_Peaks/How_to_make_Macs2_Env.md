NOTE: the paths below are the OLD scratch location. The scripts use /projects/c832500103@colostate.edu/conda_envs/macs2_env; build it there on a compute node (sbatch --wrap) and see CUT-RUN/envs/macs2_env.full.yml for the frozen versions.
# Delete broken Env
conda env remove -p /scratch/alpine/.colostate.edu/c832500103/conda_envs/macs2_env

# Install new Env 
conda create -p /scratch/alpine/.colostate.edu/c832500103/conda_envs/macs2_env \
    -c bioconda -c conda-forge \
    python=3.10 macs2 -y

"""Scheduler-neutral allocation contract; Slurm variables retain compatibility."""
import os


def allocation_id():
    return os.environ.get('ASTER_ALLOCATION_ID') or os.environ.get('SLURM_JOB_ID')


def allocation_nodes():
    return int(os.environ.get('ASTER_ALLOCATION_NODES',os.environ.get('SLURM_JOB_NUM_NODES','1')))


def allocation_cpus():
    value=os.environ.get('ASTER_CPUS_PER_TASK',os.environ.get('SLURM_CPUS_PER_TASK'))
    if not value: return None
    count=int(value)
    if count<1: raise ValueError('Allocated CPU count must be positive')
    return count


def allocation_memory_mb():
    if 'ASTER_MEMORY_MB' in os.environ:
        memory=int(os.environ['ASTER_MEMORY_MB'])
        if memory<0: raise ValueError('Allocated memory must be nonnegative')
        return memory
    value=os.environ.get('ASTER_MEMORY_MB',os.environ.get('SLURM_MEM_PER_NODE','0'))
    memory=int(value)
    if not memory and os.environ.get('SLURM_MEM_PER_CPU'):
        memory=int(os.environ['SLURM_MEM_PER_CPU'])*(allocation_cpus() or 1)
    return memory

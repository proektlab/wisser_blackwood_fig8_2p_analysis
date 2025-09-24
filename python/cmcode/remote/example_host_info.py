"""
Example file holding local network info, for use in running commands remotely
and cluster processing using ipyparallel

If you want to use this functionality, change this file to match your network topology
and then uncomment the import in remote/remoteops.py.
"""
from cmcode.remote.host_info import NetworkInfo

# shared dir for ipyparallel
ipyprofile_dir_windows = 'Z:\\eblackwood\\.ipython\\profile_default'
ipyprofile_dir_unix = '/mnt/labstuff/eblackwood/.ipython/profile_default'

network_hosts = NetworkInfo()

# Normal PCs for cluster/remote processing
# See definition of HostInfo class in host_info.py for what each field means
network_hosts.add_host(
    name='happy',
    self_name='happy',
    ssh_name='happy.proektlab',
    is_pc=False,
    envname='caiman',
    n_cores=32
)

network_hosts.add_host(
    name='dopey',
    self_name='Dopey',
    ssh_name='dopey.proektlab',
    is_pc=True,
    envname='caiman-test',
    n_cores=32
)

network_hosts.add_host(
    name='sleepy',
    self_name='sleepy.proektlab.local',
    ssh_name='sleepy.proektlab',
    is_pc=False,
    envname='caiman',
    n_cores=56
)

# SLURM-managed cluster
network_hosts.add_host(
    name='node01.abc',
    self_name='node01.local',
    ssh_user='sally',
    ssh_name='node01.abc',
    is_pc=False,
    n_cores=32,
    envname='caiman'
)

# Can add specific SLURM partitions to run jobs on
network_hosts.add_partition(
    parent_host='node01.abc',
    name='main',
    cores_per_node={
        'node01.local': 32,
        'node02.local': 32
    },
    set_default=True
)

network_hosts.add_partition(
    parent_host='node01.abc',
    name='gpu',
    cores_per_node={
        f'mini{n:02d}': 16 for n in range(1, 17)
    } | {
        'gpu01.abc': 64
    }
)

# Add other entry points to same SLURM cluster
network_hosts.add_host_alias(
    base_host='node01.abc',
    name='node02.abc',
    ssh_name='node02.abc',
    self_name='node02.local'
)

# Put this at the end to use info entered above for local host
# if it is one of the network nodes, rather than trying to infer by introspecting
network_hosts.add_localhost()
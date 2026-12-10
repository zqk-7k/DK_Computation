# Settings of the calculation package. This is the only file that has to be edited.
# 计算包的设置。只需要改这一个文件。

# ---------------------------------------------------------------------------------------------
# 1. How ORCA is made available on this machine  /  怎样在这台机器上加载 ORCA
#    Put the "module load" lines of your centre inside setup_env, or leave it empty and give the full path below.
#    If "module" is unknown inside a batch job, start with:  source /etc/profile
#    把超算上的 module load 命令写在 setup_env 里；或者留空，在下面给出 orca 的完整路径。
setup_env() {
  :   # example / 例如:  module purge; module load openmpi/4.1.6 orca/6.1.0
}
ORCA=""          # full path of the orca program; empty = use the one found by "which orca"
                 # orca 程序的完整路径；留空则用 which orca 找到的那个

# ---------------------------------------------------------------------------------------------
# 2. Resources of one job  /  每个作业的资源
NPROCS=16        # cores per job                / 每个作业的核数
MEM_GB=64        # memory per job, GB           / 每个作业的内存 (GB)
                 # Memory matters more than cores: the open-shell coupled-cluster step needs 6 to 16 GB per process,
                 # and with less memory the script uses fewer processes than the job has cores. 8 GB per core or more is best.
                 # 内存比核数更要紧：开壳层耦合簇每个进程要 6-16 GB，内存不够时脚本会自动少开进程。每核 8 GB 以上最好。
WALLTIME=48:00:00     # H:M:S, the longest the queue allows, up to 72 hours / 队列允许的最长时间，最多 72 小时
PARTITION=""     # queue or partition name      / 队列（分区）名，没有就留空
ACCOUNT=""       # account or project, if needed / 项目或账户名，不需要就留空
USE_MEM_DIRECTIVE=1   # 0 if the centre forbids a memory request in the job header / 若超算不允许在作业头里写内存，改成 0
SCRATCH=""       # node-local directory for ORCA's temporary files, for example SCRATCH="$TMPDIR" or SCRATCH=/tmp.
                 # Empty: ORCA runs inside work/<species>/ on the shared file system. The largest coupled-cluster
                 # steps are expected to write 20 to 100 GB of temporary files each while they run; see AGENTS.md, step 2.
                 # 计算节点本地盘上放 ORCA 临时文件的目录；留空则直接在共享盘的 work/ 里算。大分子的耦合簇
                 # 运行时估计每个要写 20-100 GB 临时文件，共享盘慢或配额小就应当设置它。

# ---------------------------------------------------------------------------------------------
# 3. What to compute  /  算什么
SCHEDULER=""     # slurm | pbs | lsf | none ; empty = detect   / 作业系统，留空自动识别；none 表示直接在当前机器上跑
LEVEL=full       # full = also RI-MP2 and DLPNO-CCSD(T) ; dft = only the density-functional steps (fast, less accurate)
                 # full 包括 RI-MP2 和 DLPNO-CCSD(T)；dft 只做密度泛函那几步（快，精度低一些）
MAX_HEAVY=99     # species with more non-hydrogen atoms than this are skipped / 重原子数超过它的物种先不算
ORDER=large_first    # large_first | small_first. Large first: the longest steps start at the beginning of a job and
                     # have its whole wall time. / 先算大分子：最费时的步骤从作业一开始就跑，能用满整个时限
VALIDATE_MAX_HEAVY=3 # canonical CCSD(T) and DLPNO/def2-QZVPP checks for species up to this size / 小分子上的方法对照，做到几个重原子为止

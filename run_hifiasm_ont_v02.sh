#!/bin/sh
# Assign input arguments to variables
# Sample command line: ./run_hifiasm_ont_v02.sh hifiasm research_long \
# /scratch_isilon/groups/assembly/data/projects/BGE/qqOdiTrog/assembly/s02.1_p01.1_Filtlong/ont.filtlong.fastq.gz \
# 128 qqOdiTrog_hifiasm_ont /scratch_isilon/groups/assembly/data/projects/BGE/qqOdiTrog/asm2_hifiasm/s03.3_p02.1_hifiasm 24:00:00 qqOdiTrog

PROGRAM=${1:-hifiasm}
# SLURM partition: research_long has no time limit; research allows up to 12 h
PARTITION=${2:-research_long}
ONT=${3:-/scratch_isilon/groups/assembly/data/projects/BGE/qqOdiTrog/assembly/s02.1_p01.1_Filtlong/ont.filtlong.fastq.gz}
THREADS_TOTAL=${4:-128}
PREFIXOUT=${5:-qqOdiTrog_hifiasm_ont}
INPUTDIR=${6:-/scratch_isilon/groups/assembly/data/projects/BGE/qqOdiTrog/asm2_hifiasm/s03.3_p02.1_hifiasm}
TIME_TOTAL=${7:-24:00:00}
TOLID=${8:-qqOdiTrog}
HIC1=${9:-}
HIC2=${10:-}

# The account is sa_assembly; other groups can set SBATCH_ACCOUNT, which sbatch
# uses in place of the one in the job script

# Software directory; other groups can set ASSEMBLY_SOFTWARE
SOFTWARE=${ASSEMBLY_SOFTWARE:-/home/groups/assembly/software}

# Check if READ1 file exists
if [ -n "$HIC1" ] && [ ! -f "$HIC1" ]; then
  HIC1=""
fi

# Check if READ2 file exists
if [ -n "$HIC2" ] && [ ! -f "$HIC2" ]; then
  HIC2=""
fi


# Echo the variables to check their values
echo "PROGRAM: $PROGRAM"
echo "TOLID: $TOLID"
echo "Partition: $PARTITION"
echo "Threads: $THREADS_TOTAL"
echo "Time: $TIME_TOTAL"

# Create a temporary SLURM script
# Automatically creates INPUTDIR (actually the WORKDIR to run hifiasm)

TEMP_SLURM_SCRIPT="$INPUTDIR/${PROGRAM}_${THREADS_TOTAL}_$(date +%s).slurm"

cat << EOF > $TEMP_SLURM_SCRIPT
#!/bin/bash
#SBATCH --job-name=${PROGRAM}.${TOLID}.${THREADS_TOTAL}
#SBATCH --account=sa_assembly
#SBATCH --partition=$PARTITION
#SBATCH --requeue
#SBATCH --output=${PROGRAM}.${TOLID}.${THREADS_TOTAL}.%j.out
#SBATCH --error=${PROGRAM}.${TOLID}.${THREADS_TOTAL}.%j.err
#SBATCH --mem=950GB
#SBATCH -c $THREADS_TOTAL
#SBATCH --time=$TIME_TOTAL


#2. Activate environment:

source ~/.bashrc;

conda activate $SOFTWARE/conda/hifiasm0.24.0-r702/

#3. Run with HiC Phasing

mkdir -p $INPUTDIR

cd $INPUTDIR

EOF

# Add the appropriate hifiasm command based on the availability of HiC reads

if [ -n "$HIC1" ] && [ -n "$HIC2" ]; then
cat << EOF >> $TEMP_SLURM_SCRIPT
hifiasm -o $PREFIXOUT.asm -t $THREADS_TOTAL --ont --h1 $HIC1 --h2 $HIC2 $ONT 2> $PREFIXOUT.asm.log
EOF
else
cat << EOF >> $TEMP_SLURM_SCRIPT
hifiasm -o $PREFIXOUT.asm -t $THREADS_TOTAL --ont $ONT 2> $PREFIXOUT.asm.log
EOF
fi

# Added gfa2fasta conversion (fcruz)
# Gets both haps and the primary

# variable dollar symbol should be after a backslash
cat  << EOF >> $TEMP_SLURM_SCRIPT

source /home/groups/assembly/fcruz/.bashrc

 conda activate $SOFTWARE/conda/python3.6/


 for i in *.p_ctg.gfa;

 do ls -sh \$i; b=\$(basename \$i .gfa);

    echo \$b;

    gfa2fasta.pl \$i > \$b.fasta ;

    fasta-stats.py -f \$b.fasta -s \$b.stats.txt;

 done

EOF

sbatch $TEMP_SLURM_SCRIPT

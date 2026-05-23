import os
from itertools import combinations
# from concurrent.futures import ThreadPoolExecutor
import sys
sys.path.append('.')

from build_and_run_utils import run_sh_process_wait

if __name__ == '__main__':
    """
    This script runs ldsc rg for all pairs of phenotypes in the list. It uses the sumstats files from the meta GWAS and the symptom scores.
    It creates a folder for the output files and saves the commands in a bash script.
    """
    
    # Paths
    meta_sumstats_path = os.path.join('/app', 'results', 'META_GWAS_sumstats')
    eur_ld_path = os.path.join(meta_sumstats_path, 'eur_w_ld_chr/')
    outdir = os.path.join('/app', 'results', 'genetic_correlations')
    os.makedirs(outdir, exist_ok=True)
    mca_sumstats_path = os.path.join('/app','results','gwas','symptom_scores','br')

    # List of phenotypes and symptom scores
    pheno_list = ['adhd_pgc_2022', 'anx_cc_pgc_2016', 'grove2019_asd', 'kunkle2019_alzheimer', 'mullins2021_bip', 'pardinas2018_scz', 'ptsd_trans_pgc_2024', 'wray2018_mdd', 'cdg2019_cross', 'pgc2026_pfactor', 'mullins2021_bip1', 'mullins2021_bip2']
    symptom_scores_list = ['mca_pc_1', 'mca_pc_2']
    list_sumstats_path = []
    sumstats_to_pheno = {}

    # Create a list of sumstats paths and a dictionary to map them to phenotypes
    for pheno in pheno_list:
        meta_sumstats = os.path.join(meta_sumstats_path, pheno, f'{pheno}_munged.sumstats.gz')
        list_sumstats_path.append(meta_sumstats)
        sumstats_to_pheno[meta_sumstats] = pheno

    for symptom_score in symptom_scores_list:
        mca_sumstats = os.path.join(mca_sumstats_path, f'CIDI_SF_BESPOKE_{symptom_score}_aligned_gwas', f'gwas_all_chr.{symptom_score}.glm.linear_munged.sumstats.gz')
        list_sumstats_path.append(mca_sumstats)
        sumstats_to_pheno[mca_sumstats] = symptom_score

    # Create a list of all pairs of sumstats paths
    # sumstats_pairs = list(combinations(list_sumstats_path, 2))
    sumstats_pairs = [('/app/results/META_GWAS_sumstats/ptsd_trans_pgc_2024/ptsd_trans_pgc_2024_munged.sumstats.gz', sumstats) for sumstats in list_sumstats_path]
    
    # Create a bash script to run the ldsc rg commands
    for sumstats1, sumstats2 in sumstats_pairs:
        if sumstats1 == sumstats2:
            continue
        output_path = os.path.join(outdir, f'rg_{os.path.basename(sumstats_to_pheno[sumstats1])}_vs_{os.path.basename(sumstats_to_pheno[sumstats2])}')
        ldsc_cmd = ['sudo','docker','run','-it','-v','/volatile/home/jd276507/Documents/analysis/results:/app/results',
                    'ldsc','python','ldsc.py','--rg',f'{sumstats1},{sumstats2}','--ref-ld-chr',eur_ld_path,'--w-ld-chr',eur_ld_path,'--out',output_path]
        # Run the command
        run_sh_process_wait( cmd = ldsc_cmd, shell = True )
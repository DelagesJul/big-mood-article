%{
MOSTEST EXECUTION for one chromosome

Take Inputs : 
- phenotype matrix (txt file) already residualized
- plink bfiles (.bed, .bim, .fam files), quality checked

Compute the mostest

return results and zscores matrices
%}
function out = compute_mostest_for_chr(chromosome,data_path,results_path)
    addpath(genpath((pwd)));

    pheno = strcat(results_path, '/residualization/residualized_phenotypes.txt'); % full or relative path to the phenotype file adapt the name
    
    file = strcat(data_path, '/plink_extracted/chr', string(chromosome), '_imputed*.bed');   % full or relative path to plink bfile prefix
    file_info = dir(file);
    file_name = regexp(file_info(1).name, ".bed", "split");
    file_path = file_info(1).folder;
    bfile = strcat(file_path, "/", file_name{1});
    
    directory = strcat(results_path, '/mostest/chromosome_', string(chromosome)); % prefix for the output files

    % create directory if not already exist
    if ~isfolder(directory)
        mkdir(directory);
    end

    out = strcat(directory,'/mostest_chr_', string(chromosome));

    cd(fileparts(which('mostest.m')))
    mostest;   % starts the analysis
end

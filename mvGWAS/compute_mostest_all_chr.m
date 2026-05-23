
addpath(genpath((pwd)));

config_parameters = yaml.loadFile('config_parameters.yml');
chromosomes = getfield(config_parameters,'mvGWAS','chromosomes');

results_path = read_ini('config_paths.ini', 'USER_DATA', 'RESULTS');
data_path = read_ini('config_paths.ini', 'USER_DATA', 'DATA');

for i=13:length(chromosomes)
    disp("Start mostest on chromosome " + string(chromosomes{i}))
    compute_mostest_for_chr(chromosomes{i},data_path,results_path)
end

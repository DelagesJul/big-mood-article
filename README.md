# big-mood-article
This repository contains the script for the following article: Neurogenetic architecture of dimensional mood dysregulation in the general population.

Authors: J. Delages, U. Boureau, C. Laidi, B. Cogneau, N. Neu, V. Frouin, A. Grigis, S. Jamain, E. Duchesnay, P. Favre, C. Philippe


## Files organisation : 

## **At root**
Theses files need to be adapted. They will be used in every other process and will enable you to choose different parameters, and to work with your own paths.

### `config_paths.ini` : 
Dictionnary of the different paths used. 
Here is were you put the paths to your folders.

### `config_parameters.yml` : 
Dictionnary of the different varaibles used. 
Here is were you change the variables used in the code.

The variables are sorted by class, in which they will be used.

If you add variables, you need to add them in the related code, often by adding a condition in this code, and what to do in this condition.

## Starting an analysis

* create a folder for the analysis with 'results' and 'data' subfolders
* copy the ROIs inside the folder "data/ROIs"
* fill in the two configuration files
* run config/generate_config_log.py - it will generates a config log at config/logs/ with a task.txt files
* follow the steps in the tasks.txt files (some tasks are optional)

If you are having questions, do not hesitate to contact the following authors : ju.delages@gmail.com, cathy.philippe@cea.fr, pauline.favre@inserm.fr.

import nibabel as nib
import numpy as np
from nilearn import datasets
import json
from tqdm import tqdm
import os
import configparser

def map_network(yeo_7, yeo_17): 
    mapping_network = {}
    num_rois = int(yeo_7.get_fdata().max()) + 1
    for i in tqdm(range(0,num_rois)):
        for j in range(0,num_rois):
            if ((yeo_7.get_fdata() == i).astype(np.int32) == (yeo_17.get_fdata() == j).astype(np.int32)).all():
                if i==0 and j==0:
                    continue
                mapping_network[i] = j
    return mapping_network

def map_network_label(yeo_7_network, yeo_17_network, mapping_network):
    mapping_network_label = {}
    for key in mapping_network:
        index = key -1
        mapping_network_label[yeo_7_network.labels[index].astype(str).split('7Networks_')[1]] = yeo_17_network.labels[mapping_network[key]-1].astype(str).split('17Networks_')[1]
    return mapping_network_label


def main():
    config = configparser.ConfigParser() 
    config.read('config_paths.ini')

    yeo_7_network = datasets.fetch_atlas_schaefer_2018(n_rois=200, yeo_networks=7, resolution_mm=2)
    yeo_7 = nib.load(yeo_7_network.maps)
    yeo_17_network = datasets.fetch_atlas_schaefer_2018(n_rois=200, yeo_networks=17, resolution_mm=2)
    yeo_17 = nib.load(yeo_17_network.maps)

    mapping_network = map_network(yeo_7, yeo_17)
    mapping_network_label = map_network_label(yeo_7_network, yeo_17_network, mapping_network)

    mapping_path = os.path.join(config['USER_DATA']['DATA'], 'ROIs', 'mapping_network')

    with open(os.path.join(mapping_path, 'mapping_yeo_network_label.json'), 'w') as outfile: 
        json.dump(mapping_network_label, outfile, indent=4)


if __name__ == '__main__':
    main()
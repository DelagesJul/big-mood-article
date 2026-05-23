import os
import argparse
import configparser
import glob
import pandas as pd
import nibabel as nib
import numpy as np
from nilearn import datasets

def split_atlas(raw_roi_dir, outdir):
    atlas_nifti = glob.glob(os.path.join(raw_roi_dir, '*.nii.gz'))[0]
    atlas = nib.load(atlas_nifti)
    atlas_data = atlas.get_fdata()

    # Get the number of ROIs and their names
    num_rois = int(atlas_data.max())

    roi_labels = glob.glob(os.path.join(raw_roi_dir, '*.txt'))[0]
    labels_df = pd.read_csv(roi_labels, sep='\t', header=None, index_col=0)
    labels_df = labels_df.iloc[:,0].reset_index(drop=True)

    removed_pattern = ['17Networks_', '7Networks_']

    # Iterate over each ROI and save it as a separate NIfTI file
    for roi_index in range(1, num_rois + 1):
        roi_data = (atlas_data == roi_index).astype(np.int32)  # Convert to int32
        roi_img = nib.Nifti1Image(roi_data, atlas.affine, header=atlas.header)
        # Get the ROI name or use a default name
        roi_name = labels_df.iloc[roi_index - 1]
        for pattern in removed_pattern:
            roi_name = roi_name.replace(pattern, '')
        # Save the ROI as a separate NIfTI file
        output_path = os.path.join(outdir, f'{roi_name}.nii.gz')
        nib.save(roi_img, output_path)
        print(f'Saved ROI {roi_name} to {output_path}')

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--atlas_name', type=str, required=True, help="atlas to split")

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    atlas_name = args.atlas_name

    raw_roi_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'raw_ROIs', atlas_name)

    splitted_roi_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'splitted_ROIs')
    os.makedirs(splitted_roi_dir, exist_ok=True)

    outdir = os.path.join(splitted_roi_dir, atlas_name)
    os.makedirs(outdir, exist_ok=True)

    split_atlas(raw_roi_dir, outdir)
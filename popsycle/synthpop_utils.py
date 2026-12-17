import numpy as np 
from astropy.table import Table
import h5py
from glob import glob
from numpy.lib import recfunctions as rfn
import pdb

default_mag_cols = [
    		'ubv_J', 'ubv_H', 'ubv_K',
    		'ukirt_J', 'ukirt_H', 'ukirt_K',
    		'ubv_U', 'ubv_B', 'ubv_V', 'ubv_I', 'ubv_R'
    		'ztf_g', 'ztf_r', 'ztf_i',
    		'sdss_u', 'sdss_g', 'sdss_r', 'sdss_i', 'sdss_z',
			'euclid_VIS',
			'nirc2_H','nirc2_J','nirc2_Kp',
            'ogle_I','ogle_Rw','ogle_V',
            'roman_f062','roman_f087','roman_f106','roman_f129',
            'roman_f146','roman_f158','roman_f184','roman_f213',
            'rubin_g','rubin_i','rubin_r','rubin_u','rubin_y','rubin_z']

def rename_app_mags_h5(h5_file, mag_cols = default_mag_cols):
	"""
	For SynthPop catalogs generated before the app mag labeling update, you
	can relabel the columns with this.
	"""
	rename_h5 = {c: c+'_app' for c in mag_cols}
	rename_h5.update({c: c+'_app' for c in ['m_'+m for m in mag_cols]})

    with h5py.File(h5_file, "r+") as hf:
	    for key in hf.keys():
	        if '_' not in key:
	            print('working on', key)
	            data = hf[key][:]
	            data = rfn.rename_fields(data, rename_h5)
	            del hf[key]
	            hf.create_dataset(key, data=data)
    return

def rename_app_mags_fits(fits_file, mag_cols = default_mag_cols):
	"""
	For SynthPop catalogs generated before the app mag labeling update, you
	can relabel the columns with this.
	"""
	rename_fits = {c: c[:-2]+'_app_L' for c in [m+'_L' for m in mag_cols]}
	rename_fits.update({c: c[:-2]+'_app_S' for c in [m+'_S' for m in mag_cols]})
	rename_fits.update({c: c[:-2]+'_app_N' for c in [m+'_N' for m in mag_cols]})
	rename_fits.update({c: c+'_app' for c in ['m_'+m for m in mag_cols]})

    t = Table.read(fits_file)
    for old_name, new_name in rename_fits.items():
        if old_name in t.colnames:
            t.rename_column(old_name, new_name)
            print('   ', old_name, '->', new_name)
    t.write(fits_file, overwrite=True)


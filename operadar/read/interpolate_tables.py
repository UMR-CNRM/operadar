#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
"""
4D Hypercube Interpolation for Scattering Coefficients.

This module provides multilinear interpolation in 4D space (Elevation, Temperature, 
Fw, Content) for radar scattering simulations.

Created on Thu Apr 23 11:13:59 2026
@author: augrosc & davidcl
"""

import numpy as np
from typing import List, Tuple, Dict, Union
import warnings


def get_bounds(val: np.ndarray, val_min: float, val_max: float, step: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute lower and upper grid bounds for interpolation.
    
    For values exactly on the maximum boundary, ensures the interval
    [val_max - step, val_max] is used to avoid division by zero.
    
    Parameters
    ----------
    val : np.ndarray
        Input values (can be any shape)
    val_min, val_max : float
        Grid boundaries
    step : float
        Grid step size
        
    Returns
    -------
    val_inf, val_sup : Tuple[np.ndarray, np.ndarray]
        Lower and upper bound arrays (same shape as val)
    """
    # Clip values to grid range first
    val_clipped = np.clip(val, val_min, val_max)
    
    # Calculate normalized coordinate
    norm = (val_clipped - val_min) / step
    idx = np.floor(norm).astype(int)
    
    # For values at the maximum boundary, use the last valid interval
    n_intervals = int(np.round((val_max - val_min) / step))
    idx = np.clip(idx, 0, n_intervals - 1)
    
    val_inf = idx * step + val_min
    val_sup = val_inf + step
    
    # Ensure sup doesn't exceed max (numerical safety)
    val_sup = np.minimum(val_sup, val_max)
    
    return val_inf, val_sup


def get_linear_index(T: np.ndarray, E: np.ndarray, Fw: np.ndarray, M: np.ndarray,
                     T_min: float, E_min: float, Fw_min: float, M_min: float,
                     step_T: float, step_E: float, step_Fw: float, step_M: float,
                     n_T: int, n_E: int, n_Fw: int, n_M: int) -> np.ndarray:
    """
    Compute linear index into a flattened 4D grid (T, E, Fw, M) with C-order.
    
    Indices are clipped to valid range [0, n-1] for safety.
    """
    # Calculate integer indices
    # The corners are grid nodes: round to the nearest index. np.floor gave the previous node when the
    # division fell just below the integer (e.g. (-5.98 + 7) / 0.02 = 50.999...), so that the interpolation
    # used the values of the previous content (or Fw) for part of the grid intervals.
    iT = np.rint((T - T_min) / step_T).astype(int)
    iE = np.rint((E - E_min) / step_E).astype(int)
    iFw = np.rint((Fw - Fw_min) / step_Fw).astype(int)
    iM = np.rint((M - M_min) / step_M).astype(int)

    # Clip to valid grid indices
    iT = np.clip(iT, 0, n_T - 1)
    iE = np.clip(iE, 0, n_E - 1)
    iFw = np.clip(iFw, 0, n_Fw - 1)
    iM = np.clip(iM, 0, n_M - 1)

    # Convert to linear index: T is slowest varying, M is fastest
    return ((iT * n_E + iE) * n_Fw + iFw) * n_M + iM


def hypercube_interpolation(
    tableDict: Dict[str, Union[Dict, np.ndarray]],
    hydrometeor: str,
    elev: np.ndarray,
    T: np.ndarray,
    Fw: np.ndarray,
    content: np.ndarray,
    columns_to_retrieve: List[str],
    test_mode: bool = False,
    content_axis: str = 'expM',
) -> Dict[str, np.ndarray]:
    """
    Perform 4D multilinear interpolation on scattering coefficient tables.
    
    Interpolates in the space: (Elevation, Temperature, Fw, Content) where Content (content M, or mean mass
    M/N of the 2-moment tables of layout per_particle) is log10-transformed and Fw is linear.
    
    Parameters
    ----------
    tableDict : dict
        Dictionary containing lookup tables with keys like:
        'Tcmin', 'Tcmax', 'Tcstep', 'ELEVmin', etc. for grid geometry
        and scattering coefficient arrays per hydrometeor.
    hydrometeor : str
        Hydrometeor type (key for tableDict sub-dictionaries)
    elev : np.ndarray
        Elevation angles [degrees]
    T : np.ndarray
        Temperature [°C]
    Fw : np.ndarray
        Liquid water fraction
    content : np.ndarray
        Water content [kg/m^3 or similar]
    columns_to_retrieve : List[str]
        List of scattering coefficient names to interpolate (e.g., ['sighh', 'sighv'])
    test_mode : bool, optional
        If True, prints debug information for random sample points
    content_axis : str, optional
        Grid of the fourth axis: 'expM' (content M, kg m-3) or 'expMmean' (mean mass M/N of the 2-moment
        tables with layout per_particle, kg); content is then the mean mass
        
    Returns
    -------
    dict
        Dictionary with interpolated values for each requested column
        
    Raises
    ------
    ValueError
        If input arrays have mismatched shapes
    KeyError
        If required keys are missing from tableDict
    """
    # --- 1. Input Validation ---
    # Ensure all input arrays have the same shape
    input_arrays = {'elev': elev, 'T': T, 'Fw': Fw, 'content': content}
    shapes = [arr.shape for arr in input_arrays.values()]
    if len(set(shapes)) != 1:
        raise ValueError(f"Input arrays must have same shape. Got shapes: {dict(zip(input_arrays.keys(), shapes))}")
    
    # Check required tableDict keys exist
    required_keys = ['Tcmin', 'Tcmax', 'Tcstep', 'ELEVmin', 'ELEVmax', 'ELEVstep',
                     f'{content_axis}min', f'{content_axis}max', f'{content_axis}step']
    for key in required_keys:
        if key not in tableDict or hydrometeor not in tableDict[key]:
            raise KeyError(f"Missing required key: tableDict['{key}']['{hydrometeor}']")
    
    # --- 2. Variable Preparation ---
    # Log-transform content (mass)
    expntM = np.full_like(content, -100.0)  # Default for zero content
    mask_positive = content > 0
    expntM[mask_positive] = np.log10(content[mask_positive])
    
    # Liquid water fraction (linear axis)
    Fw_min, Fw_max, step_Fw = (tableDict['Fwmin'][hydrometeor],
                               tableDict['Fwmax'][hydrometeor],
                               tableDict['Fwstep'][hydrometeor])
    
    # --- 3. Grid Geometry ---
    T_min, T_max, step_T = (tableDict['Tcmin'][hydrometeor], 
                            tableDict['Tcmax'][hydrometeor], 
                            tableDict['Tcstep'][hydrometeor])
    elev_min, elev_max, step_elev = (tableDict['ELEVmin'][hydrometeor], 
                                     tableDict['ELEVmax'][hydrometeor], 
                                     tableDict['ELEVstep'][hydrometeor])
    expntM_min, expntM_max, step_expntM = (tableDict[f'{content_axis}min'][hydrometeor],
                                           tableDict[f'{content_axis}max'][hydrometeor],
                                           tableDict[f'{content_axis}step'][hydrometeor])
    
    # Calculate grid dimensions
    n_T = int(np.round((T_max - T_min) / step_T)) + 1
    n_elev = int(np.round((elev_max - elev_min) / step_elev)) + 1
    n_Fw = int(np.round((Fw_max - Fw_min) / step_Fw)) + 1
    n_expntM = int(np.round((expntM_max - expntM_min) / step_expntM)) + 1
    
    # --- 4. Compute Interpolation Bounds ---
    T_inf, T_sup = get_bounds(T, T_min, T_max, step_T)
    elev_inf, elev_sup = get_bounds(elev, elev_min, elev_max, step_elev)
    Fw_inf, Fw_sup = get_bounds(Fw, Fw_min, Fw_max, step_Fw)
    expntM_inf, expntM_sup = get_bounds(expntM, expntM_min, expntM_max, step_expntM)
    
    # --- 5. Compute Interpolation Weights ---
    # Avoid division by zero (can happen if step is 0 or values identical)
    eps = 1e-12
    
    wT = np.clip((T - T_inf) / np.maximum(T_sup - T_inf, eps), 0, 1)
    wE = np.clip((elev - elev_inf) / np.maximum(elev_sup - elev_inf, eps), 0, 1)
    wFw = np.clip((Fw - Fw_inf) / np.maximum(Fw_sup - Fw_inf, eps), 0, 1)
    wM = np.clip((expntM - expntM_inf) / np.maximum(expntM_sup - expntM_inf, eps), 0, 1)
    
    # --- 6. Generate 16 Corners of 4D Hypercube ---
    # Each corner is a combination of (lower/upper) for each dimension
    # 0 = lower (inf), 1 = upper (sup)
    corners = np.array([[i, j, k, l] 
                       for i in [0, 1] 
                       for j in [0, 1] 
                       for k in [0, 1] 
                       for l in [0, 1]])  # Shape: (16, 4)
    
    # --- 7. Compute Corner Coordinates and Weights ---
    # Vectorized computation for all 16 corners: shape (16, N), N = number of points
    N = elev.size
    T_inf_r = T_inf.ravel()
    T_sup_r = T_sup.ravel()
    elev_inf_r = elev_inf.ravel()
    elev_sup_r = elev_sup.ravel()
    Fw_inf_r = Fw_inf.ravel()
    Fw_sup_r = Fw_sup.ravel()
    expntM_inf_r = expntM_inf.ravel()
    expntM_sup_r = expntM_sup.ravel()
    
    # Expand dims for broadcasting: (16, 1) vs (N,)
    corner_T = np.where(corners[:, 0:1] == 0, T_inf_r, T_sup_r)
    corner_E = np.where(corners[:, 1:2] == 0, elev_inf_r, elev_sup_r)
    corner_Fw = np.where(corners[:, 2:3] == 0, Fw_inf_r, Fw_sup_r)
    corner_M = np.where(corners[:, 3:4] == 0, expntM_inf_r, expntM_sup_r)
    
    # Weights for each corner: product of individual dimension weights
    # (1-w) for lower, w for upper
    weight_T = np.where(corners[:, 0:1] == 0, 1.0 - wT[None, :], wT[None, :])
    weight_E = np.where(corners[:, 1:2] == 0, 1.0 - wE[None, :], wE[None, :])
    weight_Fw = np.where(corners[:, 2:3] == 0, 1.0 - wFw[None, :], wFw[None, :])
    weight_M = np.where(corners[:, 3:4] == 0, 1.0 - wM[None, :], wM[None, :])
    
    corner_weights = weight_T * weight_E * weight_Fw * weight_M  # (16, N)
    
    # --- 8. Compute Linear Indices ---
    idx_all = get_linear_index(
        corner_T, corner_E, corner_Fw, corner_M,
        T_min, elev_min, Fw_min, expntM_min,
        step_T, step_elev, step_Fw, step_expntM,
        n_T, n_elev, n_Fw, n_expntM
    )
    
    # --- 9. Interpolate Each Requested Column ---
    scatCoefsDict = {}
    
    for column in columns_to_retrieve:
        if column not in tableDict:
            warnings.warn(f"Column '{column}' not found in tableDict, returning zeros")
            scatCoefsDict[column] = np.zeros_like(elev)
            continue
            
        if hydrometeor not in tableDict[column]:
            warnings.warn(f"Hydrometeor '{hydrometeor}' not found in tableDict['{column}'], returning zeros")
            scatCoefsDict[column] = np.zeros_like(elev)
            continue
        
        table_values = tableDict[column][hydrometeor]
        
        # Fetch values at all 16 corners: shape (16, N)
        vals_at_corners = table_values[idx_all]
        
        # Weighted sum: sum over 16 corners
        interpolated = np.sum(corner_weights * vals_at_corners, axis=0)
        
        # Reshape back to original input shape
        scatCoefsDict[column] = interpolated.reshape(elev.shape)
    
    # --- 10. Debug Output ---
    if test_mode:
        np.random.seed(42)  # Reproducible sampling
        sample_size = min(5, N)
        sample_indices = np.random.choice(N, size=sample_size, replace=False)
        
        print(f"\n=== Debug Info (showing {sample_size} random points) ===")
        print(f"Grid dims: T={n_T}, E={n_elev}, Fw={n_Fw}, M={n_expntM}")
        
        for i, idx in enumerate(sample_indices):
            print(f"\nPoint {i+1} (flat idx {idx}):")
            print(f"  Inputs: elev={elev.flat[idx]:.2f}, T={T.flat[idx]:.2f}, "
                  f"Fw={Fw.flat[idx]:.4f}, M={expntM.flat[idx]:.4f}")
            for col in columns_to_retrieve[:3]:  # Limit output
                if col in scatCoefsDict:
                    print(f"  {col} = {scatCoefsDict[col].flat[idx]:.6e}")
    
    return scatCoefsDict




# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
import os, sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
import matplotlib as mpl
import matplotlib.pyplot as plt
from .tables import read_table_params, read_table_dataframe, table_exists, is_per_particle, at_concentration

# ====== BASIC DEFINITIONS ====== #
# Plot style
pol_label=10
pol_legend=10
pol_title=14
pol_suptitle=12
lw=1.5
ls_method={'Tmatrix':'-',
           'Rayleigh':'--',
           }
nameHydrometeors = {'ii':'Pristine ice',
                    'ss':'Dry Snow',
                    'gg':'Dry Graupel',
                    'cl':'Cloud Water (over land)',
                    'cs':'Cloud Water (over sea)',
                    'rr':'Rain',
                    'wg':'Wet Graupel',
                    'hh':'Dry Hail',
                    'wh':'Wet Hail',
                    }
# Selected number concentration for primary ice (ICE3)
Nii=1000 # 10**2.9 ~ 794

# Plot axes/units
pltX={'D':'Deq',
      'M':'M',
      }
pltunit={'D':'mm',
         'M':r'kg m$^{-3}$',
         }
dmax_dict={'ii':5, # in mm
           'ss':10,
           'gg':50,
           'cl':2,
           'cs':2,
           'rr':10,
           'wg':50,
           'hh':100,
           'wh':100,
           }
unit={'Zh':'dBZ',
      'Zdr':'dB',
      'Kdp':u'\u00B0'+r' km$^{-1}$',
      'Rhohv':'/',
      }
# Table selection
T_dict = {'ii':-30,
          'ss':-10,
          'gg':0,
          'cl':5,
          'cs':5,
          'rr':10,
          'wg':10,
          'hh':0, # dry hail tables stop at 0 C
          'wh':10,
          }
# Base configuration
base_cfg = {'ii':{'SIGBETA':0.0,
                  'ARfunc':'CNST',
                  'ARvalue':1.0,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'RY19dry',
                  },
            'ss':{'SIGBETA':0.0,
                  'ARfunc':'AUds',
                  'ARvalue':0.75,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'RY19dry',
                  },
            'gg':{'SIGBETA':0.0,
                  'ARfunc':'RYdg',
                  'ARvalue':0.8,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'RY19dry',
                  },
            'wg':{'SIGBETA':0.0,
                  'ARfunc':'RYwg',
                  'ARvalue':0.8,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'LBwetgr',
                  },
            'rr':{'SIGBETA':0.0,
                  'ARfunc':'BR02',
                  'ARvalue':1.0,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'Liebe91',
                  },
            'cl':{'SIGBETA':0.0,
                  'ARfunc':'CNST',
                  'ARvalue':1.0,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'Liebe91',
                  },
            'cs':{'SIGBETA':0.0,
                  'ARfunc':'CNST',
                  'ARvalue':1.0,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'Liebe91',
                  },
            'hh':{'SIGBETA':0.0,
                  'ARfunc':'RYdg',
                  'ARvalue':0.8,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'RY19dry',
                  },
            'wh':{'SIGBETA':0.0,
                  'ARfunc':'RYwg',
                  'ARvalue':0.8,
                  'DSTYfunc':'RHOX',
                  'Frim':1.0,
                  'DIEL':'LBwetgr',
                  },
            }



# ====== FUNCTIONS ====== #
def get_Y_min_max(var,hydro,xAxis):
    ymin_dict,ymax_dict={},{}
    for dpol in ['Zh','Zdr','Kdp','Rhohv']: ymin_dict[dpol],ymax_dict[dpol]={'D':{},'M':{}},{'D':{},'M':{}}
    # ZH
    ymin_dict["Zh"]['M'] = {'ii':-30,'ss':-30,'gg':-20,'cs':-60,'cl':-60,'rr':0,'wg':-20,'hh': 20,'wh': 20}
    ymax_dict["Zh"]['M'] = {'ii': 50,'ss': 50,'gg': 60,'cs':20,'cl': 20,'rr': 70,'wg': 60,'hh':100,'wh':100}
    ymin_dict["Zh"]['D'] = {'ii':-40,'ss':-60,'gg':-10,'cs':-60,'cl':-60,'rr':-20,'wg':-10,'hh': 20,'wh': 20}
    ymax_dict["Zh"]['D'] = {'ii': 30,'ss': 30,'gg': 80,'cs':20,'cl': 20,'rr': 70,'wg': 80,'hh':100,'wh':100}
    # ZDR
    ymin_dict["Zdr"]['M'] = {'ii':-0.5,'ss':-0.5,'gg':-0.5,'cs':0,'cl':0,'rr':-0.5,'wg':-0.5,'hh':-2,'wh':-4}
    ymax_dict["Zdr"]['M'] = {'ii':6,'ss':4,'gg':2,'cl':1,'cs':1,'rr':6,'wg':4,'hh':2,'wh':10}
    ymin_dict["Zdr"]['D'] = {'ii':0,'ss':0,'gg':-0.5,'cl':0,'cs':0,'rr':-4,'wg':-4,'hh':-2,'wh':-4}
    ymax_dict["Zdr"]['D'] = {'ii':6,'ss':0.5,'gg':2,'cl':1,'cs':1,'rr':10,'wg':10,'hh':2,'wh':10}
    # KDP
    ymin_dict["Kdp"]['M'] = {'ii':-0.04,'ss':-0.01,'gg':-0.05,'cl':0,'cs':0,'rr':-0.25,'wg':-0.05,'hh':-30,'wh':-30}
    ymax_dict["Kdp"]['M'] = {'ii':0.5,'ss':0.08,'gg':0.2,'cl':1,'cs':1,'rr':5,'wg':4,'hh':20,'wh':20}
    ymin_dict["Kdp"]['D'] = {'ii':0,'ss':0,'gg':-0.1,'cl':0,'cs':0,'rr':-2,'wg':-4,'hh':-30,'wh':-30}
    ymax_dict["Kdp"]['D'] = {'ii':0.05,'ss':0.2,'gg':0.4,'cl':1,'cs':1,'rr':5,'wg':4,'hh':20,'wh':20}
    # RHOHV
    ymin_dict["Rhohv"]['M'][hydro]=0.9
    ymax_dict["Rhohv"]['M'][hydro]=1.0
    ymin_dict["Rhohv"]['D'][hydro]=0.9
    ymax_dict["Rhohv"]['D'][hydro]=1.0
    
    return ymin_dict[var][xAxis][hydro], ymax_dict[var][xAxis][hydro]



def get_table_name(axeX,band,hydro,micro='ICE3',moment=1):
    tableName={'D':f'TmatCoefDiff_{band}{hydro}',
               'M':f'TmatCoefInt_{micro}_{str(moment)}M_{band}{hydro}',
               }
    delim={'D':r"\s+",
           'M':';',
           }
    return tableName[axeX], delim[axeX]



def read_table(table_path,delim,axeX,method):
    print('Reading :',table_path)
    dpol={'Tmatrix':{},'Rayleigh':{}}
    settings={}
    # reading table options (from config file)
    df_param=pd.DataFrame([read_table_params(table_path)])
    settings['SIGBETA']=int(df_param['SIGBETA'][0])
    settings['ARfunc']=df_param['ARfunc'][0]
    settings['ARcnst']=df_param['ARcnst'][0]
    settings['DSTYfunc']=df_param['DSTYfunc'][0]
    settings['DIEL']=df_param['DIEL'][0]
    settings['Frim']=df_param['Frim'][0]
    
    # reading table variables
    df=read_table_dataframe(table_path)  # NetCDF (<table>.nc) or text table
    Tcol=df['Tc'].to_numpy()
    ELEVcol=df['ELEV'].to_numpy()
    Fwcol = df['Fw'].to_numpy()
    # 2-moment species and pristine ice: one particle per m3 as a function of the mean mass Mmean = M/N, set to
    # the concentration of the curve in plot_table
    settings['per_particle'] = is_per_particle(df)
    
    if method == 'Tmatrix':
        dpol[method]['Zh'],dpol[method]['Zdr']=df['zhh'].to_numpy(),df['zdr'].to_numpy()
        dpol[method]['Rhohv'],dpol[method]['Kdp']=df['rhohv'].to_numpy(),df['kdp'].to_numpy()
    elif method == 'Rayleigh' :
        dpol[method]['Zh'],dpol[method]['Zdr']=df['zhhR'].to_numpy(),df['zdrR'].to_numpy()
        dpol[method]['Rhohv'],dpol[method]['Kdp']=df['rhohvR'].to_numpy(),df['kdpR'].to_numpy()
    elif method == 'Both' :
        dpol['Tmatrix']['Zh'],dpol['Tmatrix']['Zdr']=df['zhh'].to_numpy(),df['zdr'].to_numpy()
        dpol['Tmatrix']['Rhohv'],dpol['Tmatrix']['Kdp']=df['rhohv'].to_numpy(),df['kdp'].to_numpy()
        dpol['Rayleigh']['Zh'],dpol['Rayleigh']['Zdr']=df['zhhR'].to_numpy(),df['zdrR'].to_numpy()
        dpol['Rayleigh']['Rhohv'],dpol['Rayleigh']['Kdp']=df['rhohvR'].to_numpy(),df['kdpR'].to_numpy()
        
    xaxis=df['Mmean' if (axeX == 'M' and settings['per_particle']) else pltX[axeX]].to_numpy()
    return settings, Tcol, ELEVcol, Fwcol, dpol,xaxis



def set_legend(whichLegend,SIGBETA,ARfunc,ARcnst,DSTYfunc,Frim,DIELfunc,Fw,Nc,isRef):
    
    if type(whichLegend)==str :
        whichLegend = [whichLegend]
    
    if isRef :
        label = '(ref) '
    else :
        label = ''
    
    if whichLegend is not None :
        for lgd_elmt in whichLegend :
            if lgd_elmt == 'canting_angle' :
                label += r'$\sigma_{\beta}=$'+str(SIGBETA)+u'\u00B0'+' '
            elif lgd_elmt == 'axis_ratio_func' :
                label += f'ARfunc:{ARfunc} '
            elif lgd_elmt == 'axis_ratio' :
                label += f'AR={ARcnst} '
            elif lgd_elmt == 'liquid_water_fraction' :
                label += f'Fw={Fw} '
            elif lgd_elmt == 'number_concentration' :
                label += f'Nc={Nc} '
            elif lgd_elmt == 'density_func' :
                if DSTYfunc == 'RHOX': DSTYfunc = 'AROME (1M)'
                if DSTYfunc == 'ICON': DSTYfunc = 'ICON-D2 (1M)'
                label += f'DSTYfunc:{DSTYfunc} '
            elif lgd_elmt == 'riming_fraction' :
                label += f'frim:{Frim} '
            elif lgd_elmt == 'diel_func' :
                label += f'DIELfunc:{DIELfunc} '
    return label


def set_subfig_title(whichRow,SIGBETA,ARfunc,ARcnst,DSTYfunc,Frim,DIELfunc,Fw,Nc):
    subfig_title = {'canting_angle' : r'$\sigma_{\beta}=$'+str(SIGBETA)+u'\u00B0',
                    'axis_ratio_func' : f'ARfunc: {ARfunc}',
                    'axis_ratio' : f'AR={ARcnst}',
                    'density_func' : f'DSTYfunc: {DSTYfunc}',
                    'riming_fraction' : f'frim={Frim}',
                    'diel_func': f'DIELfunc: {DIELfunc}',
                    'liquid_water_fraction':f'Fw={Fw}',
                    'number_concentration':f'Nc={Nc}',
                    }
    # Determine title
    if whichRow == None :
        rowTitle = ''
    else :
        rowTitle = subfig_title[whichRow]
    return rowTitle



def add_common_parameterization(hydro:str,axeX:str,param:dict,whichLegend,whichRow,Fw,Nc,isRef:bool=False):
    
    if isRef :
        common_elements = "Reference (ref) :"
        SIGBETA, DIELfunc = base_cfg[hydro]['SIGBETA'], base_cfg[hydro]['DIEL']
        ARfunc, ARcnst = base_cfg[hydro]['ARfunc'], base_cfg[hydro]['ARvalue']
        DSTYfunc, Frim = base_cfg[hydro]['DSTYfunc'], base_cfg[hydro]['Frim']
    else :
        common_elements = "Common parameterization :"
        SIGBETA, DIELfunc = param['SIGBETA'], param['DIEL']
        ARfunc, ARcnst = param['ARfunc'], param['ARcnst']
        DSTYfunc, Frim = param['DSTYfunc'], param['Frim']
    
    if DSTYfunc == 'RHOX': DSTYfunc = 'AROME (1M)'
    if DSTYfunc == 'ICON': DSTYfunc = 'ICON-D2 (1M)'
    
    # Specific case for ice in ICE3 and ICJW
    #  Nc==0 means no Nc provided when running the script
    #  --> implies that the species is considered 1-moment
    if hydro=='ii' and axeX=='M' and Nc==0 :
        Nc = Nii
    
    subfig_title = {'canting_angle' : r'$\sigma_{\beta}=$'+str(SIGBETA)+u'\u00B0',
                    'axis_ratio_func' : f'ARfunc: {ARfunc}',
                    'axis_ratio' : f'AR={ARcnst}',
                    'density_func' : f'DSTYfunc: {DSTYfunc}',
                    'riming_fraction' : f'frim={Frim}',
                    'diel_func': f'DIELfunc: {DIELfunc}',
                    'liquid_water_fraction':f'Fw={Fw}',
                    'number_concentration':f'Nc={Nc}',
                    }
    if whichLegend != None :
        if type(whichLegend) is str :
            subfig_title.pop(whichLegend)
        elif type(whichLegend) is list :
            for lgd_elmt in whichLegend :
                subfig_title.pop(lgd_elmt)
    if whichRow != None and not isRef :
        if type(whichRow) is str :
            subfig_title.pop(whichRow)
        elif type(whichRow) is list :
            for lgd_elmt in whichRow :
                subfig_title.pop(lgd_elmt)
                           
    if axeX == 'D' : subfig_title.pop('number_concentration')
    #elif axeX == 'M' : subfig_title.pop('liquid_water_fraction')
    
    for subfigElement in subfig_title.values() :
        common_elements += '\n- '+subfigElement
        
    return common_elements       


def nearest_grid_value(col:np.ndarray, value:float, name:str='', log:bool=False) -> float:
    """Value of the table grid (column col) closest to the requested value (in log10 if log=True,
    e.g. for concentrations). Prints a warning when the requested value is not on the grid, so that
    a change of grid step (e.g. Tcstep) does not silently give an empty curve."""
    grid = np.unique(col)
    dist = np.abs(np.log10(grid) - np.log10(value)) if log else np.abs(grid - value)
    chosen = grid[np.argmin(dist)]
    if not np.isclose(chosen, value, rtol=1e-3, atol=1e-6):
        print(f'\t/!\\ {name}={value} is not in the table, using the closest value {name}={chosen}')
    return chosen



def select_rows(Tcol:np.ndarray, ELEVcol:np.ndarray, Fwcol:np.ndarray, T:float, ELEV:float, Fw:float):
    """Indices of the table rows at the grid values closest to (T, ELEV, Fw)."""
    Tsel = nearest_grid_value(Tcol, T, 'Tc')
    ELEVsel = nearest_grid_value(ELEVcol, ELEV, 'ELEV')
    Fwsel = nearest_grid_value(Fwcol, Fw, 'Fw')
    return np.where((Tcol == Tsel) & (ELEVcol == ELEVsel) & (Fwcol == Fwsel))



def plot_table(h:str, axeX:str, param:dict,
               which_dpolVar:list, figAx,
               method:str, color:str, moment:int,
               legend:str|None, subfigRow:str|None,
               Fw:float, Nc:int, Fwcol:np.ndarray,
               Tcol:np.ndarray, ELEVcol:np.ndarray,
               dpolDict:dict, xaxis:np.ndarray,
               isRef:bool=False,nbRef:int=1,
               ):
    SIGBETA, DIEL = param['SIGBETA'], param['DIEL']
    ARfunc, ARcnst = param['ARfunc'], param['ARcnst']
    DSTYfunc, Frim = param['DSTYfunc'], param['Frim']
    alpha=1
    if (    base_cfg[h]['SIGBETA'] == SIGBETA 
        and base_cfg[h]['ARfunc'] == ARfunc
        and base_cfg[h]['ARvalue'] == ARcnst 
        and base_cfg[h]['DSTYfunc'] == DSTYfunc  
        and base_cfg[h]['DIEL'] == DIEL
        and base_cfg[h]['Frim'] == Frim
        ):
        isRef = True
        if nbRef == 1 :
            color='k'
        else :
            alpha=0.6
        
    rows = select_rows(Tcol, ELEVcol, Fwcol, T_dict[h], 0, Fw)
    # per_particle table (2-moment species, pristine ice): N particles per m3 of mean mass Mmean, content N Mmean
    N = (Nc if moment == 2 else Nii) if (axeX == 'M' and param.get('per_particle')) else None
    x = xaxis[rows] if N is None else N * xaxis[rows]
    lgd_label = set_legend(whichLegend=legend, SIGBETA=SIGBETA,
                           ARfunc=ARfunc, ARcnst=ARcnst,
                           DSTYfunc=DSTYfunc, Frim=Frim,
                           DIELfunc=DIEL, Fw=Fw, Nc=Nc,
                           isRef=isRef,
                           )
    subfig_title = set_subfig_title(whichRow=subfigRow, SIGBETA=SIGBETA,
                                    ARfunc=ARfunc, ARcnst=ARcnst,
                                    DSTYfunc=DSTYfunc, Frim=Frim,
                                    DIELfunc=DIEL, Fw=Fw, Nc=Nc,
                                    )
    for ivar,varName in enumerate(which_dpolVar) :
        ymin,ymax=get_Y_min_max(varName,h,axeX)
        if method == 'Both':
            listMethod = ['Tmatrix','Rayleigh']
            ls_plot = ls_method
        else : 
            listMethod = [method]
            ls_plot = ls_method
            if isRef and (legend=='liquid_water_fraction' or legend=='number_concentration'): ls_plot = {method:'--'}
        for m in listMethod :
            yaxis = dpolDict[m][varName][rows]
            if N is not None:
                yaxis = at_concentration(varName, yaxis, N)
            figAx[ivar].plot(x,yaxis,
                             label=lgd_label+f'\n{m}',
                             linewidth=lw,
                             color=color,
                             ls=ls_plot[m],
                             alpha=alpha,
                             )
        if axeX == 'D' :
            figAx[ivar].set_xlim(0,dmax_dict[h])
            figAx[ivar].set_ylim(ymin,ymax)
        elif axeX == 'M' :
            figAx[ivar].set_xlim(1e-05,1e-02)
            figAx[ivar].set_xscale('log')
            figAx[ivar].set_ylim(ymin,ymax)
        
        figAx[ivar].set_ylabel(varName+" ("+unit[varName]+")",fontsize = pol_label)
        figAx[ivar].set_xlabel(axeX+" ("+pltunit[axeX]+")",fontsize = pol_label)
        figAx[ivar].tick_params(axis='x', labelsize=pol_label)
        figAx[ivar].tick_params(axis='y', labelsize=pol_label)
        if not isRef :
            figAx[ivar].set_title(subfig_title,fontsize=pol_suptitle)



def analyse_dict(dictParam:dict,hydrometeor:str,combine:list,invertCol_and_Legend:bool) :
    
    if len(combine)==1:
        print('No legend combination possible with combine =',combine) ; sys.exit()
    if len(dictParam['axis_ratio'])<1 :
        dictParam['axis_ratio'] = [base_cfg[hydrometeor]['ARvalue']]
    if len(dictParam['canting_angle'])<1 :
        dictParam['canting_angle'] += [base_cfg[hydrometeor]['SIGBETA']]
    if len(dictParam['axis_ratio_func'])<1 :
        dictParam['axis_ratio_func'] += [base_cfg[hydrometeor]['ARfunc']]
    if len(dictParam['density_func'])<1 :
        dictParam['density_func'] += [base_cfg[hydrometeor]['DSTYfunc']]
    if len(dictParam['riming_fraction'])<1 :
        dictParam['riming_fraction'] += [base_cfg[hydrometeor]['Frim']]
    if len(dictParam['diel_func'])<1 :
        dictParam['diel_func'] += [base_cfg[hydrometeor]['DIEL']]
    if len(dictParam['liquid_water_fraction'])<1 :
        dictParam['liquid_water_fraction'] += [0.0]
    if len(dictParam['number_concentration'])<1 :
        if hydrometeor=='ii':
            dictParam['number_concentration'] += [1000]
        else:
            dictParam['number_concentration'] += [0]
    
    nb_keys = len(dictParam.keys())
    nb_items = np.sum([len(dictParam[key]) for key in dictParam.keys()])
        
    if nb_keys == nb_items :
        nrows = 1
        variation_legend = None
        variation_columns = None
    elif nb_items > nb_keys :
        nb_fixed_param = np.sum([len(item) for _,item in dictParam.items() if len(item)==1]) 
        if len(combine)>=2 : nb_fixed_param += 1
        if nb_keys-nb_fixed_param == 1 :
            nrows = 1
            if len(combine)>=2 :
                variation_legend = [key for key,item in dictParam.items() if len(item)>1 and key in combine]
                print("Will combine in legend :",variation_legend)
            else :
                variation_legend = [key for key,item in dictParam.items() if len(item)>1][0]
            variation_columns=None
        elif nb_keys-nb_fixed_param == 2 :
            if len(combine)>=2 :
                variation_legend = [key for key,item in dictParam.items() if len(item)>1 and key in combine]
                print("Will combine in legend :",variation_legend)
                variation_columns = [key for key,item in dictParam.items() if len(item)>1 and key not in combine][0]
            else :
                variations = [key for key,item in dictParam.items() if len(item)>1]
                if 'liquid_water_fraction' in variations :
                    variation_legend = 'liquid_water_fraction'
                    variations.remove('liquid_water_fraction')
                    variation_columns = variations[0]
                elif 'number_concentration' in variations :
                    variation_legend = 'number_concentration'
                    variations.remove('number_concentration')
                    variation_columns = variations[0]
                else :
                    variation_legend = variations[0]
                    variation_columns = variations[1]
            if invertCol_and_Legend :
                print('Inverting what is shown in the legend with what is displayed columnwise.')
                new_variation_columns = variation_legend
                new_variation_legend = variation_columns
                variation_legend = new_variation_legend
                variation_columns = new_variation_columns
            nrows = len(dictParam[variation_columns])
        else :
            print('')
            print('/!\\ ERROR : Only 2 parameters can vary among :',dictParam.keys())
            print('    ------> You need to fix at least',nb_fixed_param-2,'of them.')
            sys.exit()
    #print(nrows,'rows:',variation_columns,'legend:',variation_legend) ; sys.exit()
    return nrows, variation_columns, variation_legend

def sample_cmap(cmap_name, n, as_hex=False):
    """
    Sample n distinct colors from a matplotlib colormap.
    
    Parameters:
        cmap_name (str): Name of the base colormap (e.g., 'viridis')
        n (int): Number of samples to take
        as_hex (bool): If True, return hex codes; otherwise return RGB tuples
    
    Returns:
        list: List of hex strings or RGB tuples
    """
    import matplotlib.pyplot as plt
    cmap = plt.get_cmap(cmap_name)
    colors = [cmap(i / (n - 1)) if n > 1 else cmap(0) for i in range(n)]
    if as_hex:
        return [matplotlib.colors.to_hex(color) for color in colors]
    return colors


def get_colors(dictParam:dict,
               asLegend:list|str,
               combinations:tuple,
               tableDir:str,
               tableName:str,
               hydrometeor:str,
               addRef:bool=False,
               ):
    Fw = dictParam['liquid_water_fraction']
    Nc = dictParam['number_concentration']
    if type(asLegend) is str :
        nb_colors = len(dictParam[asLegend])
    elif type(asLegend) is list :
        nb_colors = 0
        for arf, ar, cant, dsty, Frim, diel in combinations :
            if table_exists(f"{tableDir}{hydrometeor}/{arf}_AR{ar:.2f}_CANT{cant}_{dsty}_Frim{Frim}_{diel}/{tableName}"):
                nb_colors += 1
        nb_colors = nb_colors * len(Fw) * len(Nc)
    
    if addRef :
        colors = mpl.colormaps['binary'](np.linspace(0.3, 1, nb_colors))
    else :
        colors = [colorName for colorName in mpl.colors.TABLEAU_COLORS.keys()][0:nb_colors]
    return colors


def get_combinations(dictParam:dict,
                     tableDir:str,
                     tableName:str,
                     hydrometeor:str,
                     ) :
    combinations = list(itertools.product(dictParam['axis_ratio_func'],
                                          dictParam['axis_ratio'],
                                          dictParam['canting_angle'],
                                          dictParam['density_func'],
                                          dictParam['riming_fraction'],
                                          dictParam['diel_func'],
                                          )
                        )
    final_combinations = []
    for arf, ar, cant, dsty, Frim, diel in combinations :
        filepath = f"{tableDir}{hydrometeor}/{arf}_AR{ar:.2f}_CANT{cant}_{dsty}_Frim{Frim}_{diel}/{tableName}"
        if table_exists(filepath):
            final_combinations += [(arf, ar, cant, dsty, Frim, diel)]
    if len(final_combinations) < 1 : sys.exit()
    return final_combinations

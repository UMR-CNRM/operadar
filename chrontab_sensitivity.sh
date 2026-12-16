#!/bin/bash
#Codi per crear carpetes i experimetns de sensibilitat - Eulàlia Busquets
#====================================================================
# 1- Canviar coses a tmatrix.f i tmatrixIntegration.f90
# 2 - Compila Tmatrix.f i TmatrixIntegration.f90
# 3 - Plot els results
# 4 - Ho guarda tot en una carpeta i esborra els altres fitxers

# Directori principal del projecte
PROJECT_TABLES="/DATA/scratch/ebusquets/programs/operadar_dir/operadar/tables_generator/"

# Model que volem utilitzar
MODEL="THOM"

# Anem al directori on és Tmatrix.f
cd "$PROJECT_TABLES/src" || exit 1

# Creem una versió temporal de Tmatrix.f substituint ICE3 per THOM
sed "s/ICE3_constants/${MODEL}_constants/g" Tmatrix.f > Tmatrix_tmp.f

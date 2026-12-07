#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

import argparse
from .forward_operator import operadar
from .load_config_file import load_configuration_file


def run_cli():
    # Reading input arguments
    parser = argparse.ArgumentParser(
        description="OPERADAR",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        usage="python3 -m operadar [-h] [--append] [--verbose] filename config")
    parser.add_argument("filename", type=str, help="Only the name of the input file, not the entire path. Use the config file to provide the path to access the file.")
    parser.add_argument("config",   type=str, help="Name of the configuration file. Before running the code, you need to create a configuration file in ./configFiles/ based on the template provided.")
    parser.add_argument("--append", action="store_true", default=False, help="Append the computed dual-polarimetric fields into the input file (default value: False)")
    parser.add_argument("--verbose", action="store_true", default=False, help="If argument provided, show more details if activated (default value: False)")
    operad_args = parser.parse_args()    
    config = load_configuration_file(operad_args.config)
    try:
        operadar(filename=operad_args.filename,
                 configuration=config,
                 get_more_details=operad_args.verbose,
                 append_in_file=operad_args.append)
    except MemoryError:
        raise SystemExit(MEMORY_ERROR_MESSAGE)


MEMORY_ERROR_MESSAGE = (
    "\nNot enough memory (MemoryError). Use a smaller subDomain in the configuration file, or run on a machine "
    "(or HPC node) with more memory: operadar needs about 1.6 GB + 56 kB per column of 90 levels.\n"
    "See the wiki page 'Execution of operadar', section 'Memory and disk space'.")

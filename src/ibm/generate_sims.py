#!/usr/bin/env python3

# Last updated: 15/12/26 EG

"""
Generates the shell commands that run stress.exe (stress.cpp).

Usage:
    python3 generate_sims.py > runs.sh      # write commands
    
Every argument passed to stress.exe is marked below as  # argv[N]  where N is
its position on the command line (argv[1] is the first argument after the exe).
Arguments argv[1]-argv[38] are the original model; argv[39]-argv[47] are the
vigilance arguments; argv[48] is group_size; argv[49] is p_mig.
All 11 arguments are passed even when vigilance is off.

"""

import os
import re
import sys
import math
import itertools
import datetime
import numpy as np
import socket as st
from scipy import optimize
from pathlib import Path


def logistic(x):
    return(1.0 / (1.0 + np.exp(-x)))

def logit(x):
    return(math.log(x/(1.0 - x)))


script_dir = Path(__file__).resolve().parent
exe = str(script_dir / "stress.exe")

### number of replicates (not passed to .exe) ###
nrep = 10

#----------------------------------------------------------------
##### ====== ARGVs[] ====== #####
#----------------------------------------------------------------

#----------------------------------------------------------------
### Mutation rates (argv[1]-argv[6]) ###
#----------------------------------------------------------------

mu_clearance = [0.0005] # argv[1]  mutation rate: hormone clearance
# combination of mutation rates for:
mu_stress_cue_influx_combis = [[0,0.005,0.0, 0.0]]
# 0   mu_stress_influx  = atof(argv[2]);
# 1   mu_h1_S  = atof(argv[3]);
# 2   mu_h1_I  = atof(argv[4]);
# 3. the cue influx (not used yet) - need to come back to this
mu_influx = [0.0005] # argv[5]  mutation rate: baseline hormone influx
mu_hstart = [0.0005] # argv[6]  mutation rate: starting hormone level of newborns

#----------------------------------------------------------------
### Mutational standard deviations (argv[7]-argv[12]) ###
#----------------------------------------------------------------

sdmu = 0.10 # argv[7]-argv[12]  (same value for all), mutational step size (sd), one per trait, in the same order as argv[1]-argv[6]

#----------------------------------------------------------------
### Environment (switch probabilities) (argv[13]-argv[14]) ###
#----------------------------------------------------------------

# switch rates as a combination of autocorrelation and risk
# autocorr (rho = 1 - (sP2NP + sNP2P)
#autocorr = np.arange(0,1,0.1)
s_P2NP = [ 0.9 ]
s_NP2P = [ 0.1 ]
autocorr = [0,0.3,0.9]

# risk (r) = sNP2P/(sP2NP + sNP2P)
#risk = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]
risk = [0.05, 0.1]

# hence:
# s_P2NP = (1-r) ( 1 - rho)
# s_NP2P = r ( 1 - rho)
s_combinations = []

for rho_i in autocorr:
    for r_i in risk:
        s_P2NP = (1 - r_i) * (1 - rho_i)
        s_NP2P = r_i * (1 - rho_i)
        s_combinations.append([round(s_P2NP,3), round(s_NP2P,3)])

#[print([s[0],s[1],s[1]/(s[0] + s[1]),1 - s[0] - s[1]]) for s in s_combinations]
#sys.exit(1)

#  Each pair is [s_P2NP, s_NP2P]:
#  argv[13] = probability per timestep of switching predator -> no predator (s_P2NP)
#  argv[14] = probability per timestep of switching no predator -> predator (s_NP2P)
# E.g.: [0.95, 0.05]   -> argv[13], argv[14]   (risk 0.05, autocorr 0.0) OR [0.665, 0.035] -> argv[13], argv[14]   (risk 0.05, autocorr 0.3), 
#       [0.90, 0.10]   -> argv[13], argv[14]   (risk 0.10, autocorr 0.0) OR [0.095, 0.005] -> argv[13], argv[14]   (risk 0.05, autocorr 0.9)
s_combinations = [[0.95, 0.05], [0.665, 0.035], [0.90, 0.10], [0.095, 0.005]]

#----------------------------------------------------------------
### Initial values for all traits (argv[15]-argv[20]) ###
#----------------------------------------------------------------

init_clearance = [0.1]  # argv[15]  initial hormone clearance
init_stress_influx = [0.4]  # argv[16]  initial stress_influx (vestigial, not used in the hormone dynamics)
init_stress_influx_slope = [0.0]  # argv[17] init_h1_S and argv[18] init_h1_I
init_influx = [0.05]  # argv[19]  initial baseline hormone influx
init_hstart = [0.5]   # argv[20]  initial starting hormone level

#----------------------------------------------------------------
### Cues, survival, damage, mortality, attacks (argv[21]-argv[34]) ###
#----------------------------------------------------------------

cue_P = [ 0.0 ] # argv[21]  probability per timestep of a predator cue when predator present
cue_NP = [ 0.0 ] # argv[22]  probability per timestep of receiving a cue in a predator-free environment
s0 = 0.0 # argv[23]  read and recorded, but not used yet
ad = [ 1.5 ] # argv[24]  power of the damage cost function, fecundity = 1 - (damage/dmax)^ad
aP = [ 1.0 ]  # argv[25]  power of the hormone level survival function. P(killed | attacked) = 1 - (hormone/zmax)^aP
opt_baseline = 0.3 # argv[26]  read and recorded, but not used yet
dmax = 1.0 # argv[27]  maximum damage
zmax = 1.0 # argv[28]  maximum hormone level
stress_influx_max = 0.25 # argv[29]  maximum hormone influx per timestep during a stress response
min_clearance = [0.01] # argv[30]  lower bound of the clearance trait


# rate at which damage is cleared over time
# 1.0: full decay, i.e
# no damage lingering after current timestep
# 0.0: no decay whatsoever
damage_clearance = [ 1.0 ] # argv[31]  fraction of damage cleared per timestep
damage_due_to_hormone = [ 1.0 ] # argv[32]  "u": damage caused per unit of hormone each timestep

mort_background = 0.002 # argv[33]  baseline mortality probability per timestep
p_att = [ 0.5 ] # argv[34]  probability per timestep of an attack when predator present

#----------------------------------------------------------------
### Run settings (argv[35]-argv[38]) ###
#----------------------------------------------------------------

maxtime = 1e06  # argv[35]  number of timesteps (generations) to run
tmax_stress_influx = [ 5 ]  # argv[36]  duration (timesteps) of the stress response after a stressor
ioind = 0  # argv[37]  0 = no pop file, 1 = write pop file, 2 = read and write
# argv[38] base_name (output file name prefix) is built further down:
# <output_dir>/sim_stress_<date>_5_timesteps<run_tag>_<run counter>

#----------------------------------------------------------------
### VIGILANCE (argv[39]-argv[47]) ###
#----------------------------------------------------------------

##---------------------------------------------------------!!** Vigilance MASTER SWITCH **!!---------------------------------------------------------##
use_vigilance = False  # argv[39] Set to True (on) or False (off) to toggle vigilance

# Vigilance parameters: argv[40]-argv[47]
init_v = 0.4  # argv[40] starting baseline vigilance
mu_v = 0.005  # argv[41] mutation rate of the vigilance alleles
sdmu_v = 0.1  # argv[42] mutational step size for vigilance
init_vigilance_influx = 0.0  # argv[43] starting strength of the vigilance -> hormone link
mu_vigilance_influx = 0.0  # argv[44] mutation rate of that link
sdmu_vigilance_influx = 0.1  # argv[45] mutational step size for that link
mv = 0.002  # argv[46] mortality cost
fecundity_power = 4.0  # argv[47] fecundity cost power
group_sizes = [1, 5, 10, 20]
p_mig = 0.1

# argv[39]-argv[47]: toggle plus the eight vigilance parameters
vigilance_str = (
    str(int(use_vigilance)) + " "
    + str(init_v) + " "
    + str(mu_v) + " "
    + str(sdmu_v) + " "
    + str(init_vigilance_influx) + " "
    + str(mu_vigilance_influx) + " "
    + str(sdmu_vigilance_influx) + " "
    + str(mv) + " "
    + str(fecundity_power) + " "
)

##### determine whether we should run jobs in background #####
background_jobs = True

if use_vigilance and init_v == 0.0 and mu_v == 0.0:
    # warnings go to stderr: stdout is the shell script
    print("WARNING: init_v = 0 and mu_v = 0, so vigilance can never be non-zero", file = sys.stderr)

# vigilance output tag
run_tag = "_Von" if use_vigilance else "_Voff"

date = datetime.datetime.now()
vigilance_folder = "vigilanceON" if use_vigilance else "vigilanceOFF"
output_dir = script_dir / f"runs_{date:%d_%m_%Y_%H%M%S}_{vigilance_folder}"
output_dir.mkdir(parents=True, exist_ok=True)

host = st.gethostname()

if re.search("anthoxanthum",host) is None and background_jobs:
    background_jobs = False

background_str = " & " if background_jobs else ""

base_name = str(output_dir / ("sim_stress_" +
        f"{date:%d}_{date:%m}_{date:%Y}_{date:%H}{date:%M}{date:%S}_" + run_tag))
ctr = 0

# make all permutations of parameter combinations
for rep_i in range(0,nrep):
    for mu_clearance_i in mu_clearance:
        for stress_cue_influx_i in mu_stress_cue_influx_combis:
    
            mu_stress_influx_i = stress_cue_influx_i[0]
            mu_stress_influx_slope_i = stress_cue_influx_i[1]
            mu_stress_influx_slope2_i = stress_cue_influx_i[2]
            mu_cue_influx_i = stress_cue_influx_i[3]

            for mu_influx_i in mu_influx:
                
                for mu_hstart_i in mu_hstart:

                    for s_combi_i in s_combinations:
                        s_P2NP_i = s_combi_i[0]
                        s_NP2P_i = s_combi_i[1]

                        for cue_P_i in cue_P:
                            for cue_NP_i in cue_NP:
                                for p_att_i in p_att:

                                    for ad_i in ad:
                                        for aP_i in aP:

                                            for min_clearance_i in min_clearance:
                                                for damage_clearance_i in damage_clearance:
                                                    for u_i in damage_due_to_hormone:

                                                        for init_clearance_i in init_clearance:
                                                            for init_stress_influx_slope_i in init_stress_influx_slope:
                                                                for init_stress_influx_i in init_stress_influx:
                                                                    for init_influx_i in init_influx:
                                                                        for init_hstart_i in init_hstart:
                                                                            for tmax_stress_influx_i, group_size_i in itertools.product(
                                                                                    tmax_stress_influx, group_sizes):

                                                                                ctr += 1
                                                                                print("echo " + str(ctr))

                                                                                base_name_i = base_name + "_"  + str(ctr)

                                                                                print(exe + " " 
                                                                                      + str(mu_clearance_i) + " " 
                                                                                      + str(mu_stress_influx_i) + " " 
                                                                                      + str(mu_stress_influx_slope_i) + " " 
                                                                                      + str(mu_stress_influx_slope2_i) + " " 
                                                                                      + str(mu_influx_i) + " " 
                                                                                      + str(mu_hstart_i) + " " 
                                                                                
                                                                                      + str(sdmu) + " " 
                                                                                      + str(sdmu) + " " 
                                                                                      + str(sdmu) + " " 
                                                                                      + str(sdmu) + " " 
                                                                                      + str(sdmu) + " " 
                                                                                      + str(sdmu) + " " 

                                                                                      + str(s_P2NP_i) + " " 
                                                                                      + str(s_NP2P_i) + " " 
                                                                                
                                                                                      + str(init_clearance_i) + " " 
                                                                                      + str(init_stress_influx_i) + " " 
                                                                                      + str(init_stress_influx_slope_i) + " " 
                                                                                      + str(init_stress_influx_slope_i) + " " 
                                                                                      + str(init_influx_i) + " " 
                                                                                      + str(init_hstart_i) + " " 
                                                                                
                                                                                      + str(cue_P_i) + " " 
                                                                                      + str(cue_NP_i) + " " 
                                                                                
                                                                                      + str(s0) + " " 
                                                                                      + str(ad_i) + " " 
                                                                                      + str(aP_i) + " " 
                                                                                
                                                                                      + str(opt_baseline) + " " 
                                                                                      + str(dmax) + " " 
                                                                                      + str(zmax) + " " 
                                                                                      + str(stress_influx_max) + " " 
                                                                                      + str(min_clearance_i) + " " 
                                                                                
                                                                                      + str(damage_clearance_i) + " " 
                                                                                      + str(u_i) + " " 
                                                                                
                                                                                      + str(mort_background) + " " 
                                                                                      + str(p_att_i) + " " 

                                                                                      + str(maxtime) + " "
                                                                                      + str(tmax_stress_influx_i) + " "
                                                                                      + str(0) + " " 
                                                                                
                                                                                      + base_name_i + " "
                                                                                      
                                                                                      + vigilance_str
                                                                                      + str(group_size_i) + " "
                                                                                      + str(p_mig) + " "
                                                                                      + str(background_str)
                                                                                      )      

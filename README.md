# V2: Integrating vigilance dynamics into the stress autocorrelation model (in progress)

## Overview

This repository contains Version 2 (V2) of a stress model adapted from the code in [Bram Kuijper’s stress repository](https://github.com/bramkuijper/stress/), which was used in [Taborsky et al, 2021.](https://www.sciencedirect.com/science/article/pii/S0169534720302536) 
The model explores how temporal autocorrelation in the environment—the tendency for environmental conditions to persist over time—affects the stress response. 

The Taborsky 2021 model accounts for individuals living alone, with the ability to effectively self-fertilise to reproduce. We were interested in how stress hormone dynamics may change in environments with multiple interacting individuals. 
To investigate this, we integrate vigilance dynamics into the equation using methods such as those in [McNamara & Houston, 1992.](https://www.sciencedirect.com/science/article/pii/S0003347205810231).

## Status

**NOT CURRENTLY FUNCTIONING.**

## To do: 
- Should attacks be drawn per individual or once per group? (From V1: the one-attack-per-group rule lowers each individual's attack risk as group size increases, even when vigilance is off)
- Should group members share one predator environment and switch together, or should environments switch independently (as in V1).
- Confirm the reproduction rule: the current group-based version chooses a local or global source group and samples both parents from it. At group size 1 this forces self-fertilisation; the V1 code samples both parents independently from the whole population.
- Should offspring inherit the vacant group's environment or receive a new environment draw?
- Then compare a group-size-1, vigilance-off run with the V1 model, then run the group-size treatments.

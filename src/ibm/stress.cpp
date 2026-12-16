// Social Stress - how does sociality (inferred from a model of vigilance) affect the stress response?
// Emily Gilford & Bram Kuijper
// Build portability fixes: qualified library names with std:: 

// important libraries
#include <ctime>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cfloat>
#include <vector>
#include <random>


// set up the random number generator using a good way of getting random seed
std::random_device rd;
unsigned seed = rd();
std::mt19937 rng_r(seed);
std::uniform_real_distribution<> uniform(0.0,1.0);

// for meiotic segregation
std::bernoulli_distribution random_allele(0.5);


// the NumGen parameter is actually the number of time steps with overlapping
// generations; it is read from the command line
int NumGen = 1000;

// population size
const int Npop = 5000;

// Individuals are stored in consecutive groups of this size
int group_size = 1;
int npatches = Npop;
double p_mig = 0.1;

// number of generations to skip when outputting data
const int skip = 500;

// track population sizes in each of the environments; these variables are
// mainly for bookkeeping
int numP = 0;
int numNP = 0;

// indicator variable if we are printing stats for this generation
bool do_stats = 0;

// keep track of the current generation number
int generation = 0;

// mutation rate parameters
double mu_clearance = 0.0;
double mu_stress_influx = 0.0;
double mu_h1_S = 0.0;
double mu_h1_I = 0.0;
double mu_influx = 0.0;
double mu_hstart = 0.0;
double sdmu_clearance = 0.0;
double sdmu_stress_influx = 0.0;
double sdmu_h1_S = 0.0;
double sdmu_h1_I = 0.0;
double sdmu_influx = 0.0;
double sdmu_hstart = 0.0;

// background mortality
double mort_background = 0.0;

double opt_baseline = 0.3;

// switch rate from P to NP
double s_P_2_NP = 0.0;

// switch rate from NP to P
double s_NP_2_P = 0.0;

// probability of attack if predator is nearby
double p_att = 1.0;

// for convenience (and speed), introduce  (equilibrium) probabilities of the
// environment being P
double pr_envt_is_P = 0.0;

// the allelic values of clearance, stress_influx, influx and hstart are
// restricted to the unit interval; for this reason, zmax and dmax should be
// equal to 1.0

// initial values for the evolving traits
double init_clearance = 0.0;
double init_h1_S = 0.0;
double init_h1_I = 0.0;
double init_stress_influx = 0.0;
double init_influx = 0.0;
double init_hstart = 0.0;

// cue probabilities; this is the cue that is given before a predation
// potentially happens if the cue is equal in environments P or NP then it is
// uninformative
double cue_P = 0.0;
double cue_NP = 0.0;

// baseline survival rate
double s0 = 0;

double ad = 1.0;
double aP = 1.0;
double dmax = 1.0;
double zmax = 1.0;
double stress_influx_max = 0.25;
double min_clearance = 1.0;
double damage_clearance = 1.0; // strength of damage feedback
double u = 1.0; // how much damage each new load of hormone causes
int tmax_stress_influx = 5; // the maximum duration post stressor that a stress influx takes

// Addition of vigilance
bool vigilance_enabled = false; // master switch to turn vigilance on (TRUE)/off (FALSE)

double init_v = 0.0; // initial baseline vigilance
double mu_v = 0.0; // mutation rate of vigilance alleles
double sdmu_v = 0.0; // mutation step size

double init_vigilance_influx = 0.0; // initial strength of V -> hormone link
double mu_vigilance_influx = 0.0;
double sdmu_vigilance_influx = 0.0;

double mv = 1.0; // mortality cost: mort_background + mv * v
double fecundity_power = 1.0; // fecundity cost: 1 - v^fecundity_power


// parameters for input/output of pop to text file; they are read from the
// command line
int ioind = 0; // 0 = none; 1 = output to file; 2 = both in/output
std::string base_name;

// mortalities across the two environments in the order NP, P
int Nmort_stats[2] = {0,0};

// keep track of number of living individuals in pop (for bookkeeping)
int num_alive = Npop;

// vector with doubles on cumulative damage levels
double fecundity_stats[2];


// the individual struct
struct Individual
{
    // diploid loci specifying the evolving traits
    // self-dependent increase/decrease in hormone
    double clearance[2];

    double stress_influx[2];

    // strength of neg feedback on stress influx
    double h1_S[2];
    
    // strength of neg feedback on normal influx
    double h1_I[2];

    // stress independent hormone influx
    double influx[2];

    // starting hormone level
    double hstart[2];
    
    // Vigilance: baseline vigilance alleles
    double v[2];
    
    // Vigilance: strength of hormone influx in response to group vigilance (V)
    double vigilance_influx[2];
    
    // Vigilance: group vigilance experienced at the last predator visit
    // with group size 1: own vigilance if predator present, else 0
    /// Used in the hormone update of the next timestep
    double V;

    // control
    double hx;

    // components of the individual's state
    double hormone; // current hormone level
    double damage;  // current damage level

    // whether individual is now living in P or not; this indicates the "true
    // situation", which need not be known by the individual
    bool envt_is_P;

    // indicator if the individual is alive
    bool alive;

    int time_since_last_stressor;
};


// storage of individuals is a single vector; each individual has indicators of
// their environment and if they are alive
std::vector<Individual> pop(Npop);
// fecundity values are stored in this variable
std::vector<double> fecundity(Npop);

// initialize simulations from command line arguments
void init_arguments(int argc, char *argv[])
{
    if (argc != 50)
    {
        std::cerr << "Expected the existing arguments, 9 vigilance arguments, "
                  << "group_size and p_mig\n";
        exit(1);
    }
    
    mu_clearance = atof(argv[1]);
    mu_stress_influx  = atof(argv[2]);
    mu_h1_S  = atof(argv[3]);
    mu_h1_I  = atof(argv[4]);
    mu_influx  = atof(argv[5]);
    mu_hstart  = atof(argv[6]);

    sdmu_clearance = atof(argv[7]);
    sdmu_stress_influx = atof(argv[8]);
    sdmu_h1_S = atof(argv[9]);
    sdmu_h1_I = atof(argv[10]);
    sdmu_influx = atof(argv[11]);
    sdmu_hstart = atof(argv[12]);

    s_P_2_NP  = atof(argv[13]);
    s_NP_2_P  = atof(argv[14]);

    init_clearance = atof(argv[15]);
    init_stress_influx  = atof(argv[16]);
    init_h1_S  = atof(argv[17]);
    init_h1_I  = atof(argv[18]);
    init_influx  = atof(argv[19]);
    init_hstart  = atof(argv[20]);

    cue_P  = atof(argv[21]);
    cue_NP  = atof(argv[22]);

    s0  = atof(argv[23]);
    ad  = atof(argv[24]);
    aP  = atof(argv[25]);
    opt_baseline = atof(argv[26]);
    dmax  = atof(argv[27]);
    zmax  = atof(argv[28]);
    stress_influx_max = atof(argv[29]);
    min_clearance = atof(argv[30]);

    damage_clearance = atof(argv[31]);
    u = atof(argv[32]);

    mort_background = atof(argv[33]);
    p_att = atof(argv[34]);
    NumGen = atoi(argv[35]);
    tmax_stress_influx = atoi(argv[36]);
    ioind = atoi(argv[37]);
    base_name = argv[38];
    
    // Vigilance additions
    if (argc > 39)
    {
        if (argc < 48)
        {
            std::cerr << "Vigilance needs all 9 extra arguments (39-47); got "
                << argc - 39 << std::endl;
            exit(1);
        }

        vigilance_enabled = atoi(argv[39]) != 0;
        init_v = atof(argv[40]);
        mu_v = atof(argv[41]);
        sdmu_v = atof(argv[42]);
        init_vigilance_influx = atof(argv[43]);
        mu_vigilance_influx = atof(argv[44]);
        sdmu_vigilance_influx = atof(argv[45]);
        mv = atof(argv[46]);
        fecundity_power = atof(argv[47]);
    }
    
    group_size = std::atoi(argv[48]);
    p_mig = std::atof(argv[49]);

    if (group_size <= 0 || Npop % group_size != 0)
    {
        std::cerr << "group_size must be positive and divide Npop exactly\n";
        exit(1);
    }

    if (p_mig < 0.0 || p_mig > 1.0)
    {
        std::cerr << "p_mig must be between 0 and 1\n";
        exit(1);
    }

    npatches = Npop / group_size;

    // equilibrium probabilities
    pr_envt_is_P = s_NP_2_P / (s_NP_2_P + s_P_2_NP);

} // end init_arguments


double g(double const h
        ,double const h1)
{
    // no feedback capacity (h1 <= 0): avoid 0/0 = NaN when h = h1 = 0
    if (h1 <= 0.0 || h > h1)
    {
        return(0);
    }

    return(1.0 - h/h1);
    }


// Vigilance: expressed vigilance phenotype, bounded to [0,1]
double effective_vigilance(Individual const &ind)
{
    if (!vigilance_enabled)
    {
        return(0.0);
    }

    return(std::clamp(0.5 * (ind.v[0] + ind.v[1]), 0.0, 1.0));
}

// mutation according to a continuum of alleles model
void mutate(
        double &G,
        double const mu,
        double const sdmu)
{

    if (uniform(rng_r) < mu)
    {
        std::normal_distribution<> allele_dist(0.0, sdmu);
        G += allele_dist(rng_r);
    }
}


// write the parameters
// (typically at the end of the output file)
void write_parameters(std::ofstream &DataFile)
{
	DataFile << std::endl
		<< std::endl
		<< "seed;" << seed << ";"<< std::endl
		<< "Npop;" << Npop << ";"<< std::endl
    << "group_size;" << group_size << ";" << std::endl
    << "npatches;" << npatches << ";" << std::endl
    << "p_mig;" << p_mig << ";" << std::endl
		<< "mu_clearance;" << mu_clearance << ";"<< std::endl
		<< "mu_stress_influx;" << mu_stress_influx << ";"<< std::endl
		<< "mu_h1_S;" << mu_h1_S << ";"<< std::endl
		<< "mu_h1_I;" << mu_h1_I << ";"<< std::endl
    << "mu_influx;" << mu_influx << ";"<< std::endl
		<< "mu_hstart;" << mu_hstart << ";"<< std::endl
		<< "sP2NP_1;" << s_P_2_NP << ";"<< std::endl
		<< "sNP2P_1;" << s_NP_2_P << ";"<< std::endl
		<< "init_clearance;" << init_clearance << ";"<< std::endl
		<< "init_stress_influx;" << init_stress_influx << ";"<< std::endl
		<< "init_h1_S;" << init_h1_S << ";"<< std::endl
		<< "init_h1_I;" << init_h1_I << ";"<< std::endl
    << "init_influx;" << init_influx << ";"<< std::endl
		<< "init_hstart;" << init_hstart << ";"<< std::endl
    << "tmax_stress_influx;" << tmax_stress_influx << ";" << std::endl
		<< "cue_P;" << cue_P << ";"<< std::endl
		<< "cue_NP;" << cue_NP << ";"<< std::endl
    << "autocorr;" << 1.0 - (s_P_2_NP + s_NP_2_P) << ";" << std::endl
    << "risk;" << s_NP_2_P/(s_P_2_NP + s_NP_2_P) <<  ";" << std::endl
		<< "s0;" << s0 << ";"<< std::endl
		<< "ad;" << ad << ";"<< std::endl
		<< "aP;" << aP << ";"<< std::endl
		<< "opt_baseline;" << opt_baseline << ";"<< std::endl
		<< "mort_background;" << mort_background << ";"<< std::endl
		<< "dmax;" << dmax << ";"<< std::endl
		<< "zmax;" << zmax << ";"<< std::endl
		<< "stress_influx_max;" << stress_influx_max << ";"<< std::endl
		<< "min_clearance;" << min_clearance << ";"<< std::endl
		<< "damage_clearance;" << damage_clearance << ";"<< std::endl
    << "u;" << u << ";"<< std::endl
		<< "p_att;" << p_att << ";"<< std::endl
    << "NumGen;" << NumGen << ";"<< std::endl
    << "vigilance;" << vigilance_enabled << ";"<< std::endl
    << "init_v;" << init_v << ";"<< std::endl
    << "mu_v;" << mu_v << ";"<< std::endl
    << "sdmu_v;" << sdmu_v << ";"<< std::endl
    << "init_vigilance_influx;" << init_vigilance_influx << ";"<< std::endl
    << "mu_vigilance_influx;" << mu_vigilance_influx << ";"<< std::endl
    << "sdmu_vigilance_influx;" << sdmu_vigilance_influx << ";"<< std::endl
    << "mv;" << mv << ";"<< std::endl
    << "fecundity_power;" << fecundity_power << ";"<< std::endl
    << "base_name;" << base_name << ";"<< std::endl;
}


// initialize the simulation by giving all the individuals genotypic values
void init_population()
{
    // set counters to 0
    numP = 0;
    numNP = 0;
    
    bool group_envt_is_P = false;

	// initialize the whole population
	for (int i = 0; i < Npop; ++i)
	{
        Individual newInd;

        // set alleles
        for (int allele_i = 0; allele_i < 2; ++allele_i)
        {
            newInd.clearance[allele_i] = init_clearance;
            newInd.stress_influx[allele_i] = init_stress_influx;
            newInd.h1_S[allele_i] = init_h1_S;
            newInd.h1_I[allele_i] = init_h1_I;
            newInd.influx[allele_i] = init_influx;
            newInd.hstart[allele_i] = init_hstart;
            // NB: init_v / 2.0 per allele mirrors social_stress exactly, which
            // makes the starting expressed vigilance init_v / 2
            newInd.v[allele_i] = vigilance_enabled ? init_v / 2.0 : 0.0;
            newInd.vigilance_influx[allele_i] =
                vigilance_enabled ? init_vigilance_influx : 0.0;
        }

        // initialize hormone level and damage
        newInd.hormone = 0.5*(newInd.hstart[0] + newInd.hstart[1]);
        newInd.hormone = std::clamp(newInd.hormone, 0.0, zmax);

        // initialize an individual at the equilibria
        newInd.damage = (damage_clearance > 0) ? u * newInd.hormone/damage_clearance : 1.0;
        newInd.damage = std::clamp(newInd.damage, 0.0, dmax);

        newInd.hx = 0;
        newInd.V = 0.0;

        // Draw one predator environment for each group.
        if (i % group_size == 0)
        {
            group_envt_is_P = uniform(rng_r) < pr_envt_is_P;
        }
        newInd.envt_is_P = group_envt_is_P;

        // make individuals alive and put in pop
        newInd.alive = true;
        pop[i] = newInd;
        newInd.time_since_last_stressor = tmax_stress_influx;

        if (newInd.envt_is_P)
        {
            ++numP;
        }
        else
        {
            ++numNP;
        }

        assert(numP + numNP <= Npop);
    }
} // end init_population


// create an offspring
void create_offspring(
        Individual &mother,
        Individual &father,
        Individual &kid,
        bool replacement_envt_is_P,
        double replacement_V)
{
    // assume allele 0 is from maternal gamete and allele 1 from paternal
    // gamete; the gametes are formed using free recombination of parental loci
    double mat_clearance = mother.clearance[random_allele(rng_r)];
    double pat_clearance = father.clearance[random_allele(rng_r)];
    double mat_stress_influx = mother.stress_influx[random_allele(rng_r)];
    double pat_stress_influx = father.stress_influx[random_allele(rng_r)];

    double mat_h1_S = mother.h1_S[random_allele(rng_r)];
    double pat_h1_S = father.h1_S[random_allele(rng_r)];

    double mat_h1_I = mother.h1_I[random_allele(rng_r)];
    double pat_h1_I = father.h1_I[random_allele(rng_r)];

    double mat_influx = mother.influx[random_allele(rng_r)];
    double pat_influx = father.influx[random_allele(rng_r)];
    double mat_hstart = mother.hstart[random_allele(rng_r)];
    double pat_hstart = father.hstart[random_allele(rng_r)];

    kid.clearance[0] = mat_clearance;
    kid.clearance[1] = pat_clearance;
    kid.stress_influx[0] = mat_stress_influx;
    kid.stress_influx[1] = pat_stress_influx;
    kid.h1_S[0] = mat_h1_S;
    kid.h1_S[1] = pat_h1_S;
    kid.h1_I[0] = mat_h1_I;
    kid.h1_I[1] = pat_h1_I;
    kid.influx[0] = mat_influx;
    kid.influx[1] = pat_influx;
    kid.hstart[0] = mat_hstart;
    kid.hstart[1] = pat_hstart;

    kid.time_since_last_stressor = tmax_stress_influx;
    // Vigilance loci: inherited from free recombination
    // Random numbers are only drawn when vigilance = TRUE
    if (vigilance_enabled)
    {
        kid.v[0] = mother.v[random_allele(rng_r)];
        kid.v[1] = father.v[random_allele(rng_r)];
        kid.vigilance_influx[0] = mother.vigilance_influx[random_allele(rng_r)];
        kid.vigilance_influx[1] = father.vigilance_influx[random_allele(rng_r)];
    }
    else
    {
        kid.v[0] = kid.v[1] = 0.0;
        kid.vigilance_influx[0] = kid.vigilance_influx[1] = 0.0;
    }

    // take into account mutation and note that allelic values are on logit
    // scale (and need not be clamped)
    for (int allele_i = 0; allele_i < 2; ++allele_i)
    {
        mutate(
                kid.clearance[allele_i],
                mu_clearance,
                sdmu_clearance);
        kid.clearance[allele_i] = std::clamp(kid.clearance[allele_i], min_clearance, 1.0);

        mutate(
                kid.stress_influx[allele_i],
                mu_stress_influx,
                sdmu_stress_influx
                );
        kid.stress_influx[allele_i] = std::clamp(kid.stress_influx[allele_i], 0.0, 1.0);
        
        mutate(
                kid.h1_S[allele_i],
                mu_h1_S,
                sdmu_h1_S
                );
        kid.h1_S[allele_i] = std::clamp(kid.h1_S[allele_i], 0.0, 1.0);
        
        mutate(
                kid.h1_I[allele_i],
                mu_h1_I,
                sdmu_h1_I
                );
        kid.h1_I[allele_i] = std::clamp(kid.h1_I[allele_i], 0.0, 1.0);

        mutate(
                kid.influx[allele_i],
                mu_influx,
                sdmu_influx);
        kid.influx[allele_i] = std::clamp(kid.influx[allele_i], 0.0, 1.0);

        mutate(
                kid.hstart[allele_i],
                mu_hstart,
                sdmu_hstart);
        kid.hstart[allele_i] = std::clamp(kid.hstart[allele_i], 0.0, 1.0);
        
        if (vigilance_enabled)
        {
            mutate(
                    kid.v[allele_i],
                    mu_v,
                    sdmu_v);
            kid.v[allele_i] = std::clamp(kid.v[allele_i], 0.0, 1.0);

            mutate(
                    kid.vigilance_influx[allele_i],
                    mu_vigilance_influx,
                    sdmu_vigilance_influx);
            kid.vigilance_influx[allele_i] =
                std::clamp(kid.vigilance_influx[allele_i], 0.0, zmax);
        }
    }

    // set hormone level and damage
    kid.hormone = 0.5*(kid.hstart[0] + kid.hstart[1]);
    kid.hormone = std::clamp(kid.hormone, 0.0, zmax);
    kid.damage = u * kid.hormone;
    kid.damage = std::clamp(kid.damage, 0.0, dmax);

    kid.hx = 0;

    // Keep the offspring in its vacancy's group and environment.
    kid.V = replacement_V;
    kid.envt_is_P = replacement_envt_is_P;

    // set kid alive
    kid.alive = true;

    // update numP and numNP
    if (kid.envt_is_P) {
        ++numP;
    } else {
        ++numNP;
    }
}


// switch between environments
void environmental_switching()
{
    for (int group_idx = 0; group_idx < npatches; ++group_idx)
    {
        int group_start = group_idx * group_size;
        bool group_envt_is_P = pop[group_start].envt_is_P;

        if (group_envt_is_P)
        {
            if (uniform(rng_r) < s_P_2_NP)
            {
                group_envt_is_P = false;
                numP -= group_size;
                numNP += group_size;
            }
        }
        else
        {
            if (uniform(rng_r) < s_NP_2_P)
            {
                group_envt_is_P = true;
                numNP -= group_size;
                numP += group_size;
            }
        }

        for (int member = 0; member < group_size; ++member)
        {
            pop[group_start + member].envt_is_P = group_envt_is_P;
        }
    }
} // end environmental_switching()


// survival of individuals
void survive(std::ofstream &datafile)
{
    // reset fecundity averages
    // that are tracked for stats
    fecundity_stats[0] = 0.0;
    fecundity_stats[1] = 0.0;

    // reset numbers of dead individuals
    // that are tracked for stats
    Nmort_stats[0] = 0;
    Nmort_stats[1] = 0;

    assert(numP >= 0);
    assert(numNP >= 0);
    assert(numP + numNP <= Npop);

    // Calculate group vigilance and choose at most one attack target per group.
    std::vector<bool> attacked(Npop, false);
    std::uniform_int_distribution<int> choose_group_member(0, group_size - 1);

    for (int group_idx = 0; group_idx < npatches; ++group_idx)
    {
        int group_start = group_idx * group_size;
        bool group_envt_is_P = pop[group_start].envt_is_P;

        double probability_none_vigilant = 1.0;

        if (group_envt_is_P)
        {
            for (int member = 0; member < group_size; ++member)
            {
                double v = effective_vigilance(pop[group_start + member]);
                probability_none_vigilant *= (1.0 - v);
            }
        }

        double group_V = group_envt_is_P
            ? 1.0 - probability_none_vigilant
            : 0.0;

        // Share the group value with every member.
        for (int member = 0; member < group_size; ++member)
        {
            pop[group_start + member].V = group_V;
        }

        // Make one attack attempt for the group.
        if (group_envt_is_P &&
            uniform(rng_r) < p_att * (1.0 - group_V))
        {
            int target = group_start + choose_group_member(rng_r);
            attacked[target] = true;
        }
    }

    // run through alive individuals in pop and implement per time step
    // predation and background mortality
    for (int ind_i = 0; ind_i < Npop; ++ind_i)
    {
        if (pop[ind_i].alive) { // all individuals ought to be alive here

            // increase time since last stressor counter
            ++pop[ind_i].time_since_last_stressor;

            // update hormone level from "background" influx and outflux
            double clearance = 0.5*(pop[ind_i].clearance[0] +
                              pop[ind_i].clearance[1]);

            double stress_influx = 0.5*(pop[ind_i].stress_influx[0] +
                                   pop[ind_i].stress_influx[1]);

            double h1_S = 0.5 * (pop[ind_i].h1_S[0] + pop[ind_i].h1_S[1]);
            
            double h1_I = 0.5 * (pop[ind_i].h1_I[0] + pop[ind_i].h1_I[1]);

            double influx = 0.5*(pop[ind_i].influx[0] +
                            pop[ind_i].influx[1]);


            // Vigilance: hormone influx driven by group vigilance. Uses the V
            // stored at the PREVIOUS predator visit. Adds 0 when vigilance is off.
            double vigilance_influx = 0.5 * (pop[ind_i].vigilance_influx[0] +
                                             pop[ind_i].vigilance_influx[1]);

            pop[ind_i].hormone = (1.0 - clearance)*pop[ind_i].hormone + influx
                + vigilance_influx * pop[ind_i].V;

            double p_cue = pop[ind_i].envt_is_P ? cue_P : cue_NP;

            if (uniform(rng_r) < p_cue) {
                // individual gets predator cue
                //pop[ind_i].hormone += stress_influx;
                pop[ind_i].time_since_last_stressor = 0;
            }

            pop[ind_i].hormone = std::clamp(pop[ind_i].hormone, 0.0, zmax);
            
            // Resolve an attack if this individual was selected for one.
            if (attacked[ind_i])
            {
                pop[ind_i].time_since_last_stressor = 0;

                double kill_prob =
                    1.0 - pow(pop[ind_i].hormone / zmax, aP);

                if (uniform(rng_r) < kill_prob)
                {
                    pop[ind_i].alive = false;
                    --num_alive;
                    --numP;
                    ++Nmort_stats[1];

                    if (num_alive == 0)
                    {
                        std::cout << "extinct" << std::endl;
                        write_parameters(datafile);
                        exit(1);
                    }
                }
            }

            if (pop[ind_i].time_since_last_stressor < tmax_stress_influx)
            {
                // if individuals are within the time interval [0,tmax_stress_influx)
                // then add stress influx and hormone-dependent stress influx
                pop[ind_i].hormone += stress_influx_max * g(pop[ind_i].hx, h1_S);
                pop[ind_i].hormone = std::clamp(pop[ind_i].hormone, 0.0, zmax);
                
                if (pop[ind_i].hx < pop[ind_i].hormone)
                {
                    pop[ind_i].hx = pop[ind_i].hormone;
                }
            }
        } // if (pop[ind_i].alive)


        if (pop[ind_i].alive) {
            // now take into account background mortality
            // Vigilance: mortality cost of vigilance, m0 + mv * v
            double v_expressed = effective_vigilance(pop[ind_i]);

            if (uniform(rng_r) < mort_background + mv * v_expressed) {
                pop[ind_i].alive = false;
                --num_alive;
                if (pop[ind_i].envt_is_P) {
                    --numP;
                    ++Nmort_stats[1];
                } else {
                    --numNP;
                    ++Nmort_stats[0];
                }
                // dead individual, no fecundity
                fecundity[ind_i] = 0.0;
                if (num_alive == 0)
                {
                    std::cout << "extinct" << std::endl;
                    write_parameters(datafile);
                    exit(1);
                }
            } else {
                // update damage levels
                pop[ind_i].damage = (1.0 - damage_clearance) * pop[ind_i].damage +
                    u * pop[ind_i].hormone;

                pop[ind_i].damage = std::clamp(pop[ind_i].damage, 0.0, dmax);
                // damage-dependent fecundity
                fecundity[ind_i] = 1.0 - pow(pop[ind_i].damage/dmax,ad);
                // vigilance: fecundity cost of vigilance, 1 - v^fecundity_power
                if (vigilance_enabled)
                {
                    fecundity[ind_i] *= 1.0 - pow(v_expressed, fecundity_power);
                }
                fecundity_stats[pop[ind_i].envt_is_P] += fecundity[ind_i];
            }
        } else { // dead individual, no fecundity
            fecundity[ind_i] = 0.0;
        }
    }
    // make fecundity stats be per capita
    fecundity_stats[0] /= numNP;
    fecundity_stats[1] /= numP;
}


// fail-safe function to do reproduction
void reproduce_check(std::ofstream &datafile)
{
    std::vector<double> group_fecundities(npatches, 0.0);
    std::vector<double> group_alive_counts(npatches, 0.0);
    double total_global_fecundity = 0.0;

    // Calculate the total fecundity and number of living individuals per group.
    for (int group_idx = 0; group_idx < npatches; ++group_idx)
    {
        int group_start = group_idx * group_size;

        for (int member = 0; member < group_size; ++member)
        {
            int ind_idx = group_start + member;
            group_fecundities[group_idx] += fecundity[ind_idx];

            if (pop[ind_idx].alive)
            {
                group_alive_counts[group_idx] += 1.0;
            }
        }

        total_global_fecundity += group_fecundities[group_idx];
    }

    // If fecundity is zero everywhere, use living individuals as equal-weight
    // group-selection candidates.
    std::vector<double> group_weights = group_fecundities;

    if (total_global_fecundity == 0.0)
    {
        group_weights = group_alive_counts;
    }

    std::discrete_distribution<int> group_distribution(
        group_weights.begin(),
        group_weights.end()
    );

    // Sample a parent from one group, weighted by fecundity.
    // If the living members of that group all have zero fecundity, sample
    // uniformly from those living members.
    auto sample_parent_from_group = [&](int source_group)
    {
        int group_start = source_group * group_size;
        std::vector<double> parent_weights(group_size, 0.0);
        double total_parent_fecundity = 0.0;

        for (int member = 0; member < group_size; ++member)
        {
            int ind_idx = group_start + member;

            if (pop[ind_idx].alive)
            {
                parent_weights[member] = fecundity[ind_idx];
                total_parent_fecundity += fecundity[ind_idx];
            }
        }

        if (total_parent_fecundity == 0.0)
        {
            for (int member = 0; member < group_size; ++member)
            {
                int ind_idx = group_start + member;

                if (pop[ind_idx].alive)
                {
                    parent_weights[member] = 1.0;
                }
            }
        }

        std::discrete_distribution<int> parent_distribution(
            parent_weights.begin(),
            parent_weights.end()
        );

        return group_start + parent_distribution(rng_r);
    };

    // Replace each dead individual with an offspring. The vacancy stays in
    // its original group.
    for (int ind_i = 0; ind_i < Npop; ++ind_i)
    {
        if (!pop[ind_i].alive)
        {
            int local_group = ind_i / group_size;

            double local_contribution =
                (1.0 - p_mig) * group_fecundities[local_group];

            double migrant_contribution =
                p_mig * total_global_fecundity / npatches;

            double total_contribution =
                local_contribution + migrant_contribution;

            int source_group = local_group;

            if (total_contribution > 0.0)
            {
                double probability_global =
                    migrant_contribution / total_contribution;

                if (uniform(rng_r) < probability_global)
                {
                    source_group = group_distribution(rng_r);
                }
            }
            else if (group_alive_counts[local_group] == 0.0)
            {
                source_group = group_distribution(rng_r);
            }

            int mother_idx = sample_parent_from_group(source_group);
            int father_idx = sample_parent_from_group(source_group);

            int vacancy_group_start = local_group * group_size;

            create_offspring(
                pop[mother_idx],
                pop[father_idx],
                pop[ind_i],
                pop[vacancy_group_start].envt_is_P,
                pop[vacancy_group_start].V
            );
        }
    }

    num_alive = Npop;
    assert(numP + numNP == Npop);
}


// write summary statistics
void write_data(std::ofstream &DataFile)
{
    double mean_clearance = 0;
    double ss_clearance = 0;
    double mean_stress_influx = 0;
    double ss_stress_influx = 0;
    double mean_h1_S = 0;
    double ss_h1_S = 0;
    double mean_h1_I = 0;
    double ss_h1_I = 0;
    double mean_influx = 0;
    double ss_influx = 0;
    double mean_hormone = 0;
    double ss_hormone = 0;
    double mean_damage = 0;
    double ss_damage = 0;

    // Vigilance stats
    double mean_v = 0;
    double ss_v = 0;
    double mean_vigilance_influx = 0;
    double ss_vigilance_influx = 0;
    double mean_V = 0;
    
    double freq_P = (double) numP / (numP + numNP);

    for (int ind_i = 0; ind_i < Npop; ++ind_i)
    {
        if (pop[ind_i].alive) { // all should be alive at this point
            // Note from Olle: phenotypes are assumed to be mean of allelic
            // values (often sum of allelic values are assumed)
            // clearance
            double clearance = 0.5*(pop[ind_i].clearance[0] +
                              pop[ind_i].clearance[1]);

            mean_clearance += clearance;
            ss_clearance += clearance * clearance;
            // stress_influx
            double stress_influx = 0.5*(pop[ind_i].stress_influx[0] +
                                   pop[ind_i].stress_influx[1]);
            mean_stress_influx += stress_influx;
            ss_stress_influx += stress_influx * stress_influx;

            double h1_S = 0.5*(pop[ind_i].h1_S[0] +
                                   pop[ind_i].h1_S[1]);

            mean_h1_S += h1_S;
            ss_h1_S += h1_S * h1_S;
            
            double h1_I = 0.5*(pop[ind_i].h1_I[0] +
                                   pop[ind_i].h1_I[1]);

            mean_h1_I += h1_I;
            ss_h1_I += h1_I * h1_I;

            // influx
            double influx = 0.5*(pop[ind_i].influx[0] +
                            pop[ind_i].influx[1]);
            mean_influx += influx;
            ss_influx += influx * influx;
            // hormone
            double hormone = pop[ind_i].hormone;
            mean_hormone += hormone;
            ss_hormone += hormone * hormone;
            // damage
            double damage = pop[ind_i].damage;
            mean_damage += damage;
            ss_damage += damage * damage;
            
            // vigilance (expressed phenotype), vigilance influx, group V
            double v_expr = effective_vigilance(pop[ind_i]);
            mean_v += v_expr;
            ss_v += v_expr * v_expr;

            double vigilance_influx = 0.5*(pop[ind_i].vigilance_influx[0] +
                                      pop[ind_i].vigilance_influx[1]);
            mean_vigilance_influx += vigilance_influx;
            ss_vigilance_influx += vigilance_influx * vigilance_influx;

            mean_V += pop[ind_i].V;
        }
    }
    mean_clearance /= Npop;
    mean_stress_influx /= Npop;
    mean_h1_S /= Npop;
    mean_h1_I /= Npop;
    mean_influx /= Npop;
    mean_hormone /= Npop;
    mean_damage /= Npop;
    // vigilance
    mean_v /= Npop;
    mean_vigilance_influx /= Npop;
    mean_V /= Npop;

    double sd_clearance = sqrt(ss_clearance / Npop - pow(mean_clearance,2.0));
    double sd_stress_influx = sqrt(ss_stress_influx / Npop -
                                   pow(mean_stress_influx,2.0));
    double sd_h1_S = sqrt(ss_h1_S / Npop -
                                   pow(mean_h1_S,2.0));
    double sd_h1_I = sqrt(ss_h1_I / Npop -
                                   pow(mean_h1_I,2.0));
    double sd_influx = sqrt(ss_influx / Npop - pow(mean_influx,2.0));
    double sd_hormone = sqrt(ss_hormone / Npop - pow(mean_hormone,2.0));
    double sd_damage = sqrt(ss_damage / Npop - pow(mean_damage,2.0));
    // max(0,.) guards against tiny negative values from rounding (which would give NaN)
    double sd_v = sqrt(std::max(0.0, ss_v / Npop - pow(mean_v,2.0)));
    double sd_vigilance_influx = sqrt(std::max(0.0,
                ss_vigilance_influx / Npop - pow(mean_vigilance_influx,2.0)));

    DataFile << generation << ";"
        << freq_P << ";"
        << mean_clearance << ";"
        << mean_stress_influx << ";"
        << mean_h1_S << ";"
        << mean_h1_I << ";"
        << mean_influx << ";"
        << mean_hormone << ";"
        << mean_damage << ";"
        << sd_clearance << ";"
        << sd_stress_influx << ";"
        << sd_h1_S << ";"
        << sd_h1_I << ";"
        << sd_influx << ";"
        << sd_hormone << ";"
        << sd_damage << ";"
        << (double)Nmort_stats[1]/numP << ";"
        << (double)Nmort_stats[0]/numNP << ";"
        << (double)fecundity_stats[1] << ";"
        << (double)fecundity_stats[0] << ";"
        << mean_v << ";" // vigilance outs
        << sd_v << ";"
        << mean_vigilance_influx << ";"
        << sd_vigilance_influx << ";"
        << mean_V << ";"
        << std::endl;
}

// write the headers of a datafile
void write_data_headers(std::ofstream &DataFile)
{
    DataFile << "generation;"
        << "freq_P" << ";"
        << "mean_clearance " << ";"
        << "mean_stress_influx" << ";"
        << "mean_h1_S" << ";"
        << "mean_h1_I" << ";"
        << "mean_influx" << ";"
        << "mean_hormone" << ";"
        << "mean_damage" << ";"
        << "sd_clearance" << ";"
        << "sd_stress_influx" << ";"
        << "sd_h1_S" << ";"
        << "sd_h1_I" << ";"
        << "sd_influx" << ";"
        << "sd_hormone" << ";"
        << "sd_damage" << ";"
        << "prop_dead_P" << ";"
        << "prop_dead_NP" << ";"
        << "mean_fecundity_P" << ";"
        << "mean_fecundity_NP" << ";"
        << "mean_v" << ";"
        << "sd_v" << ";"
        << "mean_vigilance_influx" << ";"
        << "sd_vigilance_influx" << ";"
        << "mean_group_V" << ";"
        << std::endl;
}

// iterate individuals for tmax timesteps
// to plot the stress response curve for
// different individuals
void write_simple_iter(std::ofstream &IterFile)
{
    // Number of individuals and response time steps
    int nrep = 20;
    int tmax = 500;
    int tstress = 100;

    // Simulate each sampled individual's response to one stressor
    double hormone, hormone_tplus1;
    Individual ind;

    IterFile << "time;individual;hormone;" << std::endl;

    std::uniform_int_distribution<int> rint(0, Npop - 1);

    for (int ind_i = 0; ind_i < nrep; ++ind_i)
    {
        ind = pop[rint(rng_r)];

        double clearance = 0.5 * (ind.clearance[0] + ind.clearance[1]);
        double stress_influx = 0.5 * (ind.stress_influx[0] +
                                      ind.stress_influx[1]);
        double h1_S = 0.5 * (ind.h1_S[0] + ind.h1_S[1]);
        double influx = 0.5 * (ind.influx[0] + ind.influx[1]);
        double hstart = 0.5 * (ind.hstart[0] + ind.hstart[1]);

        // Start at the individual's initial hormone level.
        hormone = std::clamp(hstart, 0.0, zmax);

        IterFile << 0 << ";" << ind_i << ";" << hormone << ";" << std::endl;

        for (int timestep = 0; timestep < tmax; ++timestep)
        {
            hormone_tplus1 = (1.0 - clearance) * hormone + influx;

            if (timestep >= tstress &&
                timestep < tstress + tmax_stress_influx)
            {
                hormone_tplus1 += stress_influx_max * g(hormone_tplus1, h1_S);
                hormone_tplus1 = std::clamp(hormone_tplus1, 0.0, zmax);

            }

            hormone_tplus1 = std::clamp(hormone_tplus1, 0.0, zmax);
            hormone = hormone_tplus1;

            // Use the same ID for every time point in this individual's trace.
            IterFile << timestep << ";" << ind_i << ";"
                     << hormone << ";" << std::endl;
        }
    }
}

// code to read population from tab-separated text file
void read_pop_from_file(std::string infilename)
{
    std::ifstream infile(infilename.c_str());
    if (!infile) {
        std::cerr << "Could not open file " << infilename << '\n';
    } else {
        // read the header line; files written by this version have four
        // extra vigilance columns at the end, older files do not
        std::string header_line;
        std::getline(infile, header_line);
        bool has_vigilance_cols =
            header_line.find("vigilance_influx_1") != std::string::npos;
        // count individuals
        int ind_i = 0;
        Individual indi;
        double clearance; // dummy variable
        double stress_influx; // dummy variable
        double h1_S; // dummy variable
        double h1_I; // dummy variable
        double influx; // dummy variable
        double hstart; // dummy variable
        int envtP = 0;
        int alv = 0;
        while (infile && ind_i < Npop) {
            infile >> indi.clearance[0];
            infile >> indi.clearance[1];
            infile >> indi.stress_influx[0];
            infile >> indi.stress_influx[1];
            infile >> indi.h1_S[0];
            infile >> indi.h1_S[1];
            infile >> indi.h1_I[0];
            infile >> indi.h1_I[1];
            infile >> indi.influx[0];
            infile >> indi.influx[1];
            infile >> indi.hstart[0];
            infile >> indi.hstart[1];
            infile >> clearance;
            infile >> stress_influx;
            infile >> h1_S;
            infile >> h1_I;
            infile >> influx;
            infile >> hstart;
            infile >> indi.hormone;
            infile >> indi.damage;
            infile >> envtP;
            indi.envt_is_P = envtP > 0;
            infile >> alv;
            indi.alive = alv > 0;
            if (has_vigilance_cols)
            {
                infile >> indi.v[0];
                infile >> indi.v[1];
                infile >> indi.vigilance_influx[0];
                infile >> indi.vigilance_influx[1];
            }
            else
            {
                // old file: start vigilance loci from the initial values
                indi.v[0] = indi.v[1] = init_v / 2.0;
                indi.vigilance_influx[0] = indi.vigilance_influx[1] =
                    init_vigilance_influx;
            }

            if (!vigilance_enabled)
            {
                indi.v[0] = indi.v[1] = 0.0;
                indi.vigilance_influx[0] = indi.vigilance_influx[1] = 0.0;
            }

            indi.V = 0.0;
            pop[ind_i] = indi;
            ++ind_i;
        }
        if (ind_i < Npop) {
            std::cerr << "Failed to read pop from " << infilename << "!\n";
        } else { // compute numP and numNP
            numP = 0;
            numNP = 0;
            for (int i = 0; i < Npop; ++i) {
                if (pop[i].envt_is_P) {
                    ++numP;
                } else {
                    ++numNP;
                }
            }
        }
        infile.close();
    }
}

// code to write population to tab-separated text file
void write_pop_to_file(std::ofstream &PopFile)
{
    // first write headers
    PopFile << "clearance_1" << "\t" << "clearance_2" << "\t"
        << "stress_influx_1" << "\t" << "stress_influx_2" << "\t"
        << "h1_S_1" << "\t" << "h1_S_2" << "\t"
        << "h1_I_1" << "\t" << "h1_I_2" << "\t"
        << "influx_1" << "\t" << "influx_2" << "\t"
        << "hstart_1" << "\t" << "hstart_2" << "\t"
        << "clearance" << "\t"
        << "stress_influx" << "\t"
        << "h1_S" << "\t"
        << "h1_I" << "\t"
        << "influx" << "\t"
        << "hstart" << "\t"
        << "hormone" << "\t"
        << "damage" << "\t"
        << "envt_is_P" << "\t"
        << "alive" << "\t"
        << "v_1" << "\t" << "v_2" << "\t"
        << "vigilance_influx_1" << "\t" << "vigilance_influx_2" << "\n";
    // then write population
    for (int ind_i = 0; ind_i < Npop; ++ind_i)
    {
        double clearance = 0.5*(pop[ind_i].clearance[0] +
                          pop[ind_i].clearance[1]);
        double stress_influx = 0.5*(pop[ind_i].stress_influx[0] +
                               pop[ind_i].stress_influx[1]);
        double h1_S = 0.5*(pop[ind_i].h1_S[0] +
                               pop[ind_i].h1_S[1]);
        double h1_I = 0.5*(pop[ind_i].h1_I[0] +
                               pop[ind_i].h1_I[1]);
        double influx = 0.5*(pop[ind_i].influx[0] +
                        pop[ind_i].influx[1]);
        double hstart = 0.5*(pop[ind_i].hstart[0] +
                        pop[ind_i].hstart[1]);
        PopFile << pop[ind_i].clearance[0] << "\t"
                << pop[ind_i].clearance[1] << "\t"
                << pop[ind_i].stress_influx[0] << "\t"
                << pop[ind_i].stress_influx[1] << "\t"
                << pop[ind_i].h1_S[0] << "\t"
                << pop[ind_i].h1_S[1] << "\t"
                << pop[ind_i].h1_I[0] << "\t"
                << pop[ind_i].h1_I[1] << "\t"
                << pop[ind_i].influx[0] << "\t"
                << pop[ind_i].influx[1] << "\t"
                << pop[ind_i].hstart[0] << "\t"
                << pop[ind_i].hstart[1] << "\t"
                << clearance << "\t"
                << stress_influx << "\t"
                << h1_S << "\t"
                << h1_I << "\t"
                << influx << "\t"
                << hstart << "\t"
                << pop[ind_i].hormone << "\t"
                << pop[ind_i].damage << "\t"
                << pop[ind_i].envt_is_P << "\t"
                << pop[ind_i].alive << "\t"
                << pop[ind_i].v[0] << "\t"
                << pop[ind_i].v[1] << "\t"
                << pop[ind_i].vigilance_influx[0] << "\t"
                << pop[ind_i].vigilance_influx[1] << "\n";
    }
}

// the guts of the code
int main(int argc, char ** argv)
{
	init_arguments(argc, argv);

    // this code makes it possible to read pop from file
    if (ioind > 1) {
        // read pop from file
        read_pop_from_file(base_name + "pop.txt");
    } else {
        // initialize as before
        init_population();
    }

    // base_name for files
    std::ofstream DataFile(base_name.c_str());
    std::ofstream IterFile((base_name + "iters.csv").c_str());

    // write some params
	write_parameters(DataFile);

    // write headers to the datafile
	write_data_headers(DataFile);

    // the main part of the code
	for (generation = 0; generation <= NumGen; ++generation)
	{
        // generation is really time step, with overlapping generations
        environmental_switching();

		survive(DataFile);

		reproduce_check(DataFile);

        do_stats = generation % skip == 0;

        // print statistics every nth generation
        if (do_stats)
		{
			write_data(DataFile);
		}
	}

    if (ioind > 0) {
        // write pop to file
        std::ofstream PopFile((base_name + "pop.txt").c_str());
        write_pop_to_file(PopFile);
    }

    // iterate the stress response curves for a subset of individuals
    write_simple_iter(IterFile);
//    // finally write some params
//	write_parameters(DataFile);
}

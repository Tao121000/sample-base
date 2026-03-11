/*
 * Copyright 2019 Gianluca Frison, Dimitris Kouzoupis, Robin Verschueren,
 * Andrea Zanelli, Niels van Duijkeren, Jonathan Frey, Tommaso Sartor,
 * Branimir Novoselnik, Rien Quirynen, Rezart Qelibari, Dang Doan,
 * Jonas Koenemann, Yutao Chen, Tobias Schöls, Jonas Schlagenhauf, Moritz Diehl
 *
 * This file is part of acados.
 *
 * The 2-Clause BSD License
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 * this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 * this list of conditions and the following disclaimer in the documentation
 * and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.;
 */

// standard
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
// acados
// #include "acados/utils/print.h"
#include "acados_c/ocp_nlp_interface.h"
#include "acados_c/external_function_interface.h"

// example specific
#include "env_0_i_0_dempc_model/env_0_i_0_dempc_model.h"
#include "env_0_i_0_dempc_constraints/env_0_i_0_dempc_constraints.h"
#include "env_0_i_0_dempc_cost/env_0_i_0_dempc_cost.h"




#include "acados_solver_env_0_i_0_dempc.h"

#define NX     ENV_0_I_0_DEMPC_NX
#define NZ     ENV_0_I_0_DEMPC_NZ
#define NU     ENV_0_I_0_DEMPC_NU
#define NP     ENV_0_I_0_DEMPC_NP
#define NBX    ENV_0_I_0_DEMPC_NBX
#define NBX0   ENV_0_I_0_DEMPC_NBX0
#define NBU    ENV_0_I_0_DEMPC_NBU
#define NSBX   ENV_0_I_0_DEMPC_NSBX
#define NSBU   ENV_0_I_0_DEMPC_NSBU
#define NSH    ENV_0_I_0_DEMPC_NSH
#define NSG    ENV_0_I_0_DEMPC_NSG
#define NSPHI  ENV_0_I_0_DEMPC_NSPHI
#define NSHN   ENV_0_I_0_DEMPC_NSHN
#define NSGN   ENV_0_I_0_DEMPC_NSGN
#define NSPHIN ENV_0_I_0_DEMPC_NSPHIN
#define NSBXN  ENV_0_I_0_DEMPC_NSBXN
#define NS     ENV_0_I_0_DEMPC_NS
#define NSN    ENV_0_I_0_DEMPC_NSN
#define NG     ENV_0_I_0_DEMPC_NG
#define NBXN   ENV_0_I_0_DEMPC_NBXN
#define NGN    ENV_0_I_0_DEMPC_NGN
#define NY0    ENV_0_I_0_DEMPC_NY0
#define NY     ENV_0_I_0_DEMPC_NY
#define NYN    ENV_0_I_0_DEMPC_NYN
// #define N      ENV_0_I_0_DEMPC_N
#define NH     ENV_0_I_0_DEMPC_NH
#define NPHI   ENV_0_I_0_DEMPC_NPHI
#define NHN    ENV_0_I_0_DEMPC_NHN
#define NPHIN  ENV_0_I_0_DEMPC_NPHIN
#define NR     ENV_0_I_0_DEMPC_NR


// ** solver data **

env_0_i_0_dempc_solver_capsule * env_0_i_0_dempc_acados_create_capsule(void)
{
    void* capsule_mem = malloc(sizeof(env_0_i_0_dempc_solver_capsule));
    env_0_i_0_dempc_solver_capsule *capsule = (env_0_i_0_dempc_solver_capsule *) capsule_mem;

    return capsule;
}


int env_0_i_0_dempc_acados_free_capsule(env_0_i_0_dempc_solver_capsule *capsule)
{
    free(capsule);
    return 0;
}


int env_0_i_0_dempc_acados_create(env_0_i_0_dempc_solver_capsule* capsule)
{
    int N_shooting_intervals = ENV_0_I_0_DEMPC_N;
    double* new_time_steps = NULL; // NULL -> don't alter the code generated time-steps
    return env_0_i_0_dempc_acados_create_with_discretization(capsule, N_shooting_intervals, new_time_steps);
}


int env_0_i_0_dempc_acados_update_time_steps(env_0_i_0_dempc_solver_capsule* capsule, int N, double* new_time_steps)
{
    if (N != capsule->nlp_solver_plan->N) {
        fprintf(stderr, "env_0_i_0_dempc_acados_update_time_steps: given number of time steps (= %d) " \
            "differs from the currently allocated number of " \
            "time steps (= %d)!\n" \
            "Please recreate with new discretization and provide a new vector of time_stamps!\n",
            N, capsule->nlp_solver_plan->N);
        return 1;
    }

    ocp_nlp_config * nlp_config = capsule->nlp_config;
    ocp_nlp_dims * nlp_dims = capsule->nlp_dims;
    ocp_nlp_in * nlp_in = capsule->nlp_in;

    for (int i = 0; i < N; i++)
    {
        ocp_nlp_in_set(nlp_config, nlp_dims, nlp_in, i, "Ts", &new_time_steps[i]);
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, i, "scaling", &new_time_steps[i]);
    }
    return 0;
}

/**
 * Internal function for env_0_i_0_dempc_acados_create: step 1
 */
void env_0_i_0_dempc_acados_create_1_set_plan(ocp_nlp_plan_t* nlp_solver_plan, const int N)
{
    assert(N == nlp_solver_plan->N);

    /************************************************
    *  plan
    ************************************************/
    nlp_solver_plan->nlp_solver = SQP_RTI;

    nlp_solver_plan->ocp_qp_solver_plan.qp_solver = FULL_CONDENSING_HPIPM;

    nlp_solver_plan->nlp_cost[0] = EXTERNAL;
    for (int i = 1; i < N; i++)
        nlp_solver_plan->nlp_cost[i] = EXTERNAL;

    nlp_solver_plan->nlp_cost[N] = EXTERNAL;

    for (int i = 0; i < N; i++)
    {
        nlp_solver_plan->nlp_dynamics[i] = DISCRETE_MODEL;
        // discrete dynamics does not need sim solver option, this field is ignored
        nlp_solver_plan->sim_solver_plan[i].sim_solver = INVALID_SIM_SOLVER;
    }

    for (int i = 0; i < N; i++)
    {nlp_solver_plan->nlp_constraints[i] = BGH;
    }
    nlp_solver_plan->nlp_constraints[N] = BGH;
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 2
 */
ocp_nlp_dims* env_0_i_0_dempc_acados_create_2_create_and_set_dimensions(env_0_i_0_dempc_solver_capsule* capsule)
{
    ocp_nlp_plan_t* nlp_solver_plan = capsule->nlp_solver_plan;
    const int N = nlp_solver_plan->N;
    ocp_nlp_config* nlp_config = capsule->nlp_config;

    /************************************************
    *  dimensions
    ************************************************/
    #define NINTNP1MEMS 17
    int* intNp1mem = (int*)malloc( (N+1)*sizeof(int)*NINTNP1MEMS );

    int* nx    = intNp1mem + (N+1)*0;
    int* nu    = intNp1mem + (N+1)*1;
    int* nbx   = intNp1mem + (N+1)*2;
    int* nbu   = intNp1mem + (N+1)*3;
    int* nsbx  = intNp1mem + (N+1)*4;
    int* nsbu  = intNp1mem + (N+1)*5;
    int* nsg   = intNp1mem + (N+1)*6;
    int* nsh   = intNp1mem + (N+1)*7;
    int* nsphi = intNp1mem + (N+1)*8;
    int* ns    = intNp1mem + (N+1)*9;
    int* ng    = intNp1mem + (N+1)*10;
    int* nh    = intNp1mem + (N+1)*11;
    int* nphi  = intNp1mem + (N+1)*12;
    int* nz    = intNp1mem + (N+1)*13;
    int* ny    = intNp1mem + (N+1)*14;
    int* nr    = intNp1mem + (N+1)*15;
    int* nbxe  = intNp1mem + (N+1)*16;

    for (int i = 0; i < N+1; i++)
    {
        // common
        nx[i]     = NX;
        nu[i]     = NU;
        nz[i]     = NZ;
        ns[i]     = NS;
        // cost
        ny[i]     = NY;
        // constraints
        nbx[i]    = NBX;
        nbu[i]    = NBU;
        nsbx[i]   = NSBX;
        nsbu[i]   = NSBU;
        nsg[i]    = NSG;
        nsh[i]    = NSH;
        nsphi[i]  = NSPHI;
        ng[i]     = NG;
        nh[i]     = NH;
        nphi[i]   = NPHI;
        nr[i]     = NR;
        nbxe[i]   = 0;
    }

    // for initial state
    nbx[0]  = NBX0;
    nsbx[0] = 0;
    ns[0] = NS - NSBX;
    nbxe[0] = 240;
    ny[0] = NY0;

    // terminal - common
    nu[N]   = 0;
    nz[N]   = 0;
    ns[N]   = NSN;
    // cost
    ny[N]   = NYN;
    // constraint
    nbx[N]   = NBXN;
    nbu[N]   = 0;
    ng[N]    = NGN;
    nh[N]    = NHN;
    nphi[N]  = NPHIN;
    nr[N]    = 0;

    nsbx[N]  = NSBXN;
    nsbu[N]  = 0;
    nsg[N]   = NSGN;
    nsh[N]   = NSHN;
    nsphi[N] = NSPHIN;

    /* create and set ocp_nlp_dims */
    ocp_nlp_dims * nlp_dims = ocp_nlp_dims_create(nlp_config);

    ocp_nlp_dims_set_opt_vars(nlp_config, nlp_dims, "nx", nx);
    ocp_nlp_dims_set_opt_vars(nlp_config, nlp_dims, "nu", nu);
    ocp_nlp_dims_set_opt_vars(nlp_config, nlp_dims, "nz", nz);
    ocp_nlp_dims_set_opt_vars(nlp_config, nlp_dims, "ns", ns);

    for (int i = 0; i <= N; i++)
    {
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nbx", &nbx[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nbu", &nbu[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nsbx", &nsbx[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nsbu", &nsbu[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "ng", &ng[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nsg", &nsg[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nbxe", &nbxe[i]);
    }

    for (int i = 0; i < N; i++)
    {
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nh", &nh[i]);
        ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, i, "nsh", &nsh[i]);
    }
    ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, N, "nh", &nh[N]);
    ocp_nlp_dims_set_constraints(nlp_config, nlp_dims, N, "nsh", &nsh[N]);
    free(intNp1mem);
return nlp_dims;
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 3
 */
void env_0_i_0_dempc_acados_create_3_create_and_set_functions(env_0_i_0_dempc_solver_capsule* capsule)
{
    const int N = capsule->nlp_solver_plan->N;
    ocp_nlp_config* nlp_config = capsule->nlp_config;

    /************************************************
    *  external functions
    ************************************************/

#define MAP_CASADI_FNC(__CAPSULE_FNC__, __MODEL_BASE_FNC__) do{ \
        capsule->__CAPSULE_FNC__.casadi_fun = & __MODEL_BASE_FNC__ ;\
        capsule->__CAPSULE_FNC__.casadi_n_in = & __MODEL_BASE_FNC__ ## _n_in; \
        capsule->__CAPSULE_FNC__.casadi_n_out = & __MODEL_BASE_FNC__ ## _n_out; \
        capsule->__CAPSULE_FNC__.casadi_sparsity_in = & __MODEL_BASE_FNC__ ## _sparsity_in; \
        capsule->__CAPSULE_FNC__.casadi_sparsity_out = & __MODEL_BASE_FNC__ ## _sparsity_out; \
        capsule->__CAPSULE_FNC__.casadi_work = & __MODEL_BASE_FNC__ ## _work; \
        external_function_param_casadi_create(&capsule->__CAPSULE_FNC__ , 1450); \
    }while(false)


    // constraints.constr_type == "BGH" and dims.nh > 0
    capsule->nl_constr_h_fun_jac = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N; i++) {
        MAP_CASADI_FNC(nl_constr_h_fun_jac[i], env_0_i_0_dempc_constr_h_fun_jac_uxt_zt);
    }
    capsule->nl_constr_h_fun = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N; i++) {
        MAP_CASADI_FNC(nl_constr_h_fun[i], env_0_i_0_dempc_constr_h_fun);
    }
    

    MAP_CASADI_FNC(nl_constr_h_e_fun_jac, env_0_i_0_dempc_constr_h_e_fun_jac_uxt_zt);
    MAP_CASADI_FNC(nl_constr_h_e_fun, env_0_i_0_dempc_constr_h_e_fun);


    // discrete dynamics
    capsule->discr_dyn_phi_fun = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N; i++)
    {
        MAP_CASADI_FNC(discr_dyn_phi_fun[i], env_0_i_0_dempc_dyn_disc_phi_fun);
    }

    capsule->discr_dyn_phi_fun_jac_ut_xt = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N; i++)
    {
        MAP_CASADI_FNC(discr_dyn_phi_fun_jac_ut_xt[i], env_0_i_0_dempc_dyn_disc_phi_fun_jac);
    }
    // external cost
    MAP_CASADI_FNC(ext_cost_0_fun, env_0_i_0_dempc_cost_ext_cost_0_fun);

    // external cost
    MAP_CASADI_FNC(ext_cost_0_fun_jac, env_0_i_0_dempc_cost_ext_cost_0_fun_jac);

    // external cost
    MAP_CASADI_FNC(ext_cost_0_fun_jac_hess, env_0_i_0_dempc_cost_ext_cost_0_fun_jac_hess);
    // external cost
    capsule->ext_cost_fun = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N-1; i++)
    {
        MAP_CASADI_FNC(ext_cost_fun[i], env_0_i_0_dempc_cost_ext_cost_fun);
    }

    capsule->ext_cost_fun_jac = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N-1; i++)
    {
        MAP_CASADI_FNC(ext_cost_fun_jac[i], env_0_i_0_dempc_cost_ext_cost_fun_jac);
    }

    capsule->ext_cost_fun_jac_hess = (external_function_param_casadi *) malloc(sizeof(external_function_param_casadi)*N);
    for (int i = 0; i < N-1; i++)
    {
        MAP_CASADI_FNC(ext_cost_fun_jac_hess[i], env_0_i_0_dempc_cost_ext_cost_fun_jac_hess);
    }
    // external cost - function
    MAP_CASADI_FNC(ext_cost_e_fun, env_0_i_0_dempc_cost_ext_cost_e_fun);
    

    // external cost - jacobian
    MAP_CASADI_FNC(ext_cost_e_fun_jac, env_0_i_0_dempc_cost_ext_cost_e_fun_jac);

    // external cost - hessian
    MAP_CASADI_FNC(ext_cost_e_fun_jac_hess, env_0_i_0_dempc_cost_ext_cost_e_fun_jac_hess);

#undef MAP_CASADI_FNC
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 4
 */
void env_0_i_0_dempc_acados_create_4_set_default_parameters(env_0_i_0_dempc_solver_capsule* capsule) {
    const int N = capsule->nlp_solver_plan->N;
    // initialize parameters to nominal value
    double* p = calloc(NP, sizeof(double));

    for (int i = 0; i <= N; i++) {
        env_0_i_0_dempc_acados_update_params(capsule, i, p, NP);
    }
    free(p);
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 5
 */
void env_0_i_0_dempc_acados_create_5_set_nlp_in(env_0_i_0_dempc_solver_capsule* capsule, const int N, double* new_time_steps)
{
    assert(N == capsule->nlp_solver_plan->N);
    ocp_nlp_config* nlp_config = capsule->nlp_config;
    ocp_nlp_dims* nlp_dims = capsule->nlp_dims;

    /************************************************
    *  nlp_in
    ************************************************/
//    ocp_nlp_in * nlp_in = ocp_nlp_in_create(nlp_config, nlp_dims);
//    capsule->nlp_in = nlp_in;
    ocp_nlp_in * nlp_in = capsule->nlp_in;

    // set up time_steps
    

    if (new_time_steps) {
        env_0_i_0_dempc_acados_update_time_steps(capsule, N, new_time_steps);
    } else {// all time_steps are identical
        double time_step = 0.1;
        for (int i = 0; i < N; i++)
        {
            ocp_nlp_in_set(nlp_config, nlp_dims, nlp_in, i, "Ts", &time_step);
            ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, i, "scaling", &time_step);
        }
    }

    /**** Dynamics ****/
    for (int i = 0; i < N; i++)
    {
        ocp_nlp_dynamics_model_set(nlp_config, nlp_dims, nlp_in, i, "disc_dyn_fun", &capsule->discr_dyn_phi_fun[i]);
        ocp_nlp_dynamics_model_set(nlp_config, nlp_dims, nlp_in, i, "disc_dyn_fun_jac",
                                   &capsule->discr_dyn_phi_fun_jac_ut_xt[i]);
    }

    /**** Cost ****/
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, 0, "ext_cost_fun", &capsule->ext_cost_0_fun);
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, 0, "ext_cost_fun_jac", &capsule->ext_cost_0_fun_jac);
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, 0, "ext_cost_fun_jac_hess", &capsule->ext_cost_0_fun_jac_hess);
    for (int i = 1; i < N; i++)
    {
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, i, "ext_cost_fun", &capsule->ext_cost_fun[i-1]);
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, i, "ext_cost_fun_jac", &capsule->ext_cost_fun_jac[i-1]);
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, i, "ext_cost_fun_jac_hess", &capsule->ext_cost_fun_jac_hess[i-1]);
    }
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, N, "ext_cost_fun", &capsule->ext_cost_e_fun);
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, N, "ext_cost_fun_jac", &capsule->ext_cost_e_fun_jac);
    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, N, "ext_cost_fun_jac_hess", &capsule->ext_cost_e_fun_jac_hess);



    /**** Constraints ****/

    // bounds for initial stage
    // x0
    int* idxbx0 = malloc(NBX0 * sizeof(int));
    idxbx0[0] = 0;
    idxbx0[1] = 1;
    idxbx0[2] = 2;
    idxbx0[3] = 3;
    idxbx0[4] = 4;
    idxbx0[5] = 5;
    idxbx0[6] = 6;
    idxbx0[7] = 7;
    idxbx0[8] = 8;
    idxbx0[9] = 9;
    idxbx0[10] = 10;
    idxbx0[11] = 11;
    idxbx0[12] = 12;
    idxbx0[13] = 13;
    idxbx0[14] = 14;
    idxbx0[15] = 15;
    idxbx0[16] = 16;
    idxbx0[17] = 17;
    idxbx0[18] = 18;
    idxbx0[19] = 19;
    idxbx0[20] = 20;
    idxbx0[21] = 21;
    idxbx0[22] = 22;
    idxbx0[23] = 23;
    idxbx0[24] = 24;
    idxbx0[25] = 25;
    idxbx0[26] = 26;
    idxbx0[27] = 27;
    idxbx0[28] = 28;
    idxbx0[29] = 29;
    idxbx0[30] = 30;
    idxbx0[31] = 31;
    idxbx0[32] = 32;
    idxbx0[33] = 33;
    idxbx0[34] = 34;
    idxbx0[35] = 35;
    idxbx0[36] = 36;
    idxbx0[37] = 37;
    idxbx0[38] = 38;
    idxbx0[39] = 39;
    idxbx0[40] = 40;
    idxbx0[41] = 41;
    idxbx0[42] = 42;
    idxbx0[43] = 43;
    idxbx0[44] = 44;
    idxbx0[45] = 45;
    idxbx0[46] = 46;
    idxbx0[47] = 47;
    idxbx0[48] = 48;
    idxbx0[49] = 49;
    idxbx0[50] = 50;
    idxbx0[51] = 51;
    idxbx0[52] = 52;
    idxbx0[53] = 53;
    idxbx0[54] = 54;
    idxbx0[55] = 55;
    idxbx0[56] = 56;
    idxbx0[57] = 57;
    idxbx0[58] = 58;
    idxbx0[59] = 59;
    idxbx0[60] = 60;
    idxbx0[61] = 61;
    idxbx0[62] = 62;
    idxbx0[63] = 63;
    idxbx0[64] = 64;
    idxbx0[65] = 65;
    idxbx0[66] = 66;
    idxbx0[67] = 67;
    idxbx0[68] = 68;
    idxbx0[69] = 69;
    idxbx0[70] = 70;
    idxbx0[71] = 71;
    idxbx0[72] = 72;
    idxbx0[73] = 73;
    idxbx0[74] = 74;
    idxbx0[75] = 75;
    idxbx0[76] = 76;
    idxbx0[77] = 77;
    idxbx0[78] = 78;
    idxbx0[79] = 79;
    idxbx0[80] = 80;
    idxbx0[81] = 81;
    idxbx0[82] = 82;
    idxbx0[83] = 83;
    idxbx0[84] = 84;
    idxbx0[85] = 85;
    idxbx0[86] = 86;
    idxbx0[87] = 87;
    idxbx0[88] = 88;
    idxbx0[89] = 89;
    idxbx0[90] = 90;
    idxbx0[91] = 91;
    idxbx0[92] = 92;
    idxbx0[93] = 93;
    idxbx0[94] = 94;
    idxbx0[95] = 95;
    idxbx0[96] = 96;
    idxbx0[97] = 97;
    idxbx0[98] = 98;
    idxbx0[99] = 99;
    idxbx0[100] = 100;
    idxbx0[101] = 101;
    idxbx0[102] = 102;
    idxbx0[103] = 103;
    idxbx0[104] = 104;
    idxbx0[105] = 105;
    idxbx0[106] = 106;
    idxbx0[107] = 107;
    idxbx0[108] = 108;
    idxbx0[109] = 109;
    idxbx0[110] = 110;
    idxbx0[111] = 111;
    idxbx0[112] = 112;
    idxbx0[113] = 113;
    idxbx0[114] = 114;
    idxbx0[115] = 115;
    idxbx0[116] = 116;
    idxbx0[117] = 117;
    idxbx0[118] = 118;
    idxbx0[119] = 119;
    idxbx0[120] = 120;
    idxbx0[121] = 121;
    idxbx0[122] = 122;
    idxbx0[123] = 123;
    idxbx0[124] = 124;
    idxbx0[125] = 125;
    idxbx0[126] = 126;
    idxbx0[127] = 127;
    idxbx0[128] = 128;
    idxbx0[129] = 129;
    idxbx0[130] = 130;
    idxbx0[131] = 131;
    idxbx0[132] = 132;
    idxbx0[133] = 133;
    idxbx0[134] = 134;
    idxbx0[135] = 135;
    idxbx0[136] = 136;
    idxbx0[137] = 137;
    idxbx0[138] = 138;
    idxbx0[139] = 139;
    idxbx0[140] = 140;
    idxbx0[141] = 141;
    idxbx0[142] = 142;
    idxbx0[143] = 143;
    idxbx0[144] = 144;
    idxbx0[145] = 145;
    idxbx0[146] = 146;
    idxbx0[147] = 147;
    idxbx0[148] = 148;
    idxbx0[149] = 149;
    idxbx0[150] = 150;
    idxbx0[151] = 151;
    idxbx0[152] = 152;
    idxbx0[153] = 153;
    idxbx0[154] = 154;
    idxbx0[155] = 155;
    idxbx0[156] = 156;
    idxbx0[157] = 157;
    idxbx0[158] = 158;
    idxbx0[159] = 159;
    idxbx0[160] = 160;
    idxbx0[161] = 161;
    idxbx0[162] = 162;
    idxbx0[163] = 163;
    idxbx0[164] = 164;
    idxbx0[165] = 165;
    idxbx0[166] = 166;
    idxbx0[167] = 167;
    idxbx0[168] = 168;
    idxbx0[169] = 169;
    idxbx0[170] = 170;
    idxbx0[171] = 171;
    idxbx0[172] = 172;
    idxbx0[173] = 173;
    idxbx0[174] = 174;
    idxbx0[175] = 175;
    idxbx0[176] = 176;
    idxbx0[177] = 177;
    idxbx0[178] = 178;
    idxbx0[179] = 179;
    idxbx0[180] = 180;
    idxbx0[181] = 181;
    idxbx0[182] = 182;
    idxbx0[183] = 183;
    idxbx0[184] = 184;
    idxbx0[185] = 185;
    idxbx0[186] = 186;
    idxbx0[187] = 187;
    idxbx0[188] = 188;
    idxbx0[189] = 189;
    idxbx0[190] = 190;
    idxbx0[191] = 191;
    idxbx0[192] = 192;
    idxbx0[193] = 193;
    idxbx0[194] = 194;
    idxbx0[195] = 195;
    idxbx0[196] = 196;
    idxbx0[197] = 197;
    idxbx0[198] = 198;
    idxbx0[199] = 199;
    idxbx0[200] = 200;
    idxbx0[201] = 201;
    idxbx0[202] = 202;
    idxbx0[203] = 203;
    idxbx0[204] = 204;
    idxbx0[205] = 205;
    idxbx0[206] = 206;
    idxbx0[207] = 207;
    idxbx0[208] = 208;
    idxbx0[209] = 209;
    idxbx0[210] = 210;
    idxbx0[211] = 211;
    idxbx0[212] = 212;
    idxbx0[213] = 213;
    idxbx0[214] = 214;
    idxbx0[215] = 215;
    idxbx0[216] = 216;
    idxbx0[217] = 217;
    idxbx0[218] = 218;
    idxbx0[219] = 219;
    idxbx0[220] = 220;
    idxbx0[221] = 221;
    idxbx0[222] = 222;
    idxbx0[223] = 223;
    idxbx0[224] = 224;
    idxbx0[225] = 225;
    idxbx0[226] = 226;
    idxbx0[227] = 227;
    idxbx0[228] = 228;
    idxbx0[229] = 229;
    idxbx0[230] = 230;
    idxbx0[231] = 231;
    idxbx0[232] = 232;
    idxbx0[233] = 233;
    idxbx0[234] = 234;
    idxbx0[235] = 235;
    idxbx0[236] = 236;
    idxbx0[237] = 237;
    idxbx0[238] = 238;
    idxbx0[239] = 239;

    double* lubx0 = calloc(2*NBX0, sizeof(double));
    double* lbx0 = lubx0;
    double* ubx0 = lubx0 + NBX0;
    // change only the non-zero elements:

    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, 0, "idxbx", idxbx0);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, 0, "lbx", lbx0);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, 0, "ubx", ubx0);
    free(idxbx0);
    free(lubx0);
    // idxbxe_0
    int* idxbxe_0 = malloc(240 * sizeof(int));
    
    idxbxe_0[0] = 0;
    idxbxe_0[1] = 1;
    idxbxe_0[2] = 2;
    idxbxe_0[3] = 3;
    idxbxe_0[4] = 4;
    idxbxe_0[5] = 5;
    idxbxe_0[6] = 6;
    idxbxe_0[7] = 7;
    idxbxe_0[8] = 8;
    idxbxe_0[9] = 9;
    idxbxe_0[10] = 10;
    idxbxe_0[11] = 11;
    idxbxe_0[12] = 12;
    idxbxe_0[13] = 13;
    idxbxe_0[14] = 14;
    idxbxe_0[15] = 15;
    idxbxe_0[16] = 16;
    idxbxe_0[17] = 17;
    idxbxe_0[18] = 18;
    idxbxe_0[19] = 19;
    idxbxe_0[20] = 20;
    idxbxe_0[21] = 21;
    idxbxe_0[22] = 22;
    idxbxe_0[23] = 23;
    idxbxe_0[24] = 24;
    idxbxe_0[25] = 25;
    idxbxe_0[26] = 26;
    idxbxe_0[27] = 27;
    idxbxe_0[28] = 28;
    idxbxe_0[29] = 29;
    idxbxe_0[30] = 30;
    idxbxe_0[31] = 31;
    idxbxe_0[32] = 32;
    idxbxe_0[33] = 33;
    idxbxe_0[34] = 34;
    idxbxe_0[35] = 35;
    idxbxe_0[36] = 36;
    idxbxe_0[37] = 37;
    idxbxe_0[38] = 38;
    idxbxe_0[39] = 39;
    idxbxe_0[40] = 40;
    idxbxe_0[41] = 41;
    idxbxe_0[42] = 42;
    idxbxe_0[43] = 43;
    idxbxe_0[44] = 44;
    idxbxe_0[45] = 45;
    idxbxe_0[46] = 46;
    idxbxe_0[47] = 47;
    idxbxe_0[48] = 48;
    idxbxe_0[49] = 49;
    idxbxe_0[50] = 50;
    idxbxe_0[51] = 51;
    idxbxe_0[52] = 52;
    idxbxe_0[53] = 53;
    idxbxe_0[54] = 54;
    idxbxe_0[55] = 55;
    idxbxe_0[56] = 56;
    idxbxe_0[57] = 57;
    idxbxe_0[58] = 58;
    idxbxe_0[59] = 59;
    idxbxe_0[60] = 60;
    idxbxe_0[61] = 61;
    idxbxe_0[62] = 62;
    idxbxe_0[63] = 63;
    idxbxe_0[64] = 64;
    idxbxe_0[65] = 65;
    idxbxe_0[66] = 66;
    idxbxe_0[67] = 67;
    idxbxe_0[68] = 68;
    idxbxe_0[69] = 69;
    idxbxe_0[70] = 70;
    idxbxe_0[71] = 71;
    idxbxe_0[72] = 72;
    idxbxe_0[73] = 73;
    idxbxe_0[74] = 74;
    idxbxe_0[75] = 75;
    idxbxe_0[76] = 76;
    idxbxe_0[77] = 77;
    idxbxe_0[78] = 78;
    idxbxe_0[79] = 79;
    idxbxe_0[80] = 80;
    idxbxe_0[81] = 81;
    idxbxe_0[82] = 82;
    idxbxe_0[83] = 83;
    idxbxe_0[84] = 84;
    idxbxe_0[85] = 85;
    idxbxe_0[86] = 86;
    idxbxe_0[87] = 87;
    idxbxe_0[88] = 88;
    idxbxe_0[89] = 89;
    idxbxe_0[90] = 90;
    idxbxe_0[91] = 91;
    idxbxe_0[92] = 92;
    idxbxe_0[93] = 93;
    idxbxe_0[94] = 94;
    idxbxe_0[95] = 95;
    idxbxe_0[96] = 96;
    idxbxe_0[97] = 97;
    idxbxe_0[98] = 98;
    idxbxe_0[99] = 99;
    idxbxe_0[100] = 100;
    idxbxe_0[101] = 101;
    idxbxe_0[102] = 102;
    idxbxe_0[103] = 103;
    idxbxe_0[104] = 104;
    idxbxe_0[105] = 105;
    idxbxe_0[106] = 106;
    idxbxe_0[107] = 107;
    idxbxe_0[108] = 108;
    idxbxe_0[109] = 109;
    idxbxe_0[110] = 110;
    idxbxe_0[111] = 111;
    idxbxe_0[112] = 112;
    idxbxe_0[113] = 113;
    idxbxe_0[114] = 114;
    idxbxe_0[115] = 115;
    idxbxe_0[116] = 116;
    idxbxe_0[117] = 117;
    idxbxe_0[118] = 118;
    idxbxe_0[119] = 119;
    idxbxe_0[120] = 120;
    idxbxe_0[121] = 121;
    idxbxe_0[122] = 122;
    idxbxe_0[123] = 123;
    idxbxe_0[124] = 124;
    idxbxe_0[125] = 125;
    idxbxe_0[126] = 126;
    idxbxe_0[127] = 127;
    idxbxe_0[128] = 128;
    idxbxe_0[129] = 129;
    idxbxe_0[130] = 130;
    idxbxe_0[131] = 131;
    idxbxe_0[132] = 132;
    idxbxe_0[133] = 133;
    idxbxe_0[134] = 134;
    idxbxe_0[135] = 135;
    idxbxe_0[136] = 136;
    idxbxe_0[137] = 137;
    idxbxe_0[138] = 138;
    idxbxe_0[139] = 139;
    idxbxe_0[140] = 140;
    idxbxe_0[141] = 141;
    idxbxe_0[142] = 142;
    idxbxe_0[143] = 143;
    idxbxe_0[144] = 144;
    idxbxe_0[145] = 145;
    idxbxe_0[146] = 146;
    idxbxe_0[147] = 147;
    idxbxe_0[148] = 148;
    idxbxe_0[149] = 149;
    idxbxe_0[150] = 150;
    idxbxe_0[151] = 151;
    idxbxe_0[152] = 152;
    idxbxe_0[153] = 153;
    idxbxe_0[154] = 154;
    idxbxe_0[155] = 155;
    idxbxe_0[156] = 156;
    idxbxe_0[157] = 157;
    idxbxe_0[158] = 158;
    idxbxe_0[159] = 159;
    idxbxe_0[160] = 160;
    idxbxe_0[161] = 161;
    idxbxe_0[162] = 162;
    idxbxe_0[163] = 163;
    idxbxe_0[164] = 164;
    idxbxe_0[165] = 165;
    idxbxe_0[166] = 166;
    idxbxe_0[167] = 167;
    idxbxe_0[168] = 168;
    idxbxe_0[169] = 169;
    idxbxe_0[170] = 170;
    idxbxe_0[171] = 171;
    idxbxe_0[172] = 172;
    idxbxe_0[173] = 173;
    idxbxe_0[174] = 174;
    idxbxe_0[175] = 175;
    idxbxe_0[176] = 176;
    idxbxe_0[177] = 177;
    idxbxe_0[178] = 178;
    idxbxe_0[179] = 179;
    idxbxe_0[180] = 180;
    idxbxe_0[181] = 181;
    idxbxe_0[182] = 182;
    idxbxe_0[183] = 183;
    idxbxe_0[184] = 184;
    idxbxe_0[185] = 185;
    idxbxe_0[186] = 186;
    idxbxe_0[187] = 187;
    idxbxe_0[188] = 188;
    idxbxe_0[189] = 189;
    idxbxe_0[190] = 190;
    idxbxe_0[191] = 191;
    idxbxe_0[192] = 192;
    idxbxe_0[193] = 193;
    idxbxe_0[194] = 194;
    idxbxe_0[195] = 195;
    idxbxe_0[196] = 196;
    idxbxe_0[197] = 197;
    idxbxe_0[198] = 198;
    idxbxe_0[199] = 199;
    idxbxe_0[200] = 200;
    idxbxe_0[201] = 201;
    idxbxe_0[202] = 202;
    idxbxe_0[203] = 203;
    idxbxe_0[204] = 204;
    idxbxe_0[205] = 205;
    idxbxe_0[206] = 206;
    idxbxe_0[207] = 207;
    idxbxe_0[208] = 208;
    idxbxe_0[209] = 209;
    idxbxe_0[210] = 210;
    idxbxe_0[211] = 211;
    idxbxe_0[212] = 212;
    idxbxe_0[213] = 213;
    idxbxe_0[214] = 214;
    idxbxe_0[215] = 215;
    idxbxe_0[216] = 216;
    idxbxe_0[217] = 217;
    idxbxe_0[218] = 218;
    idxbxe_0[219] = 219;
    idxbxe_0[220] = 220;
    idxbxe_0[221] = 221;
    idxbxe_0[222] = 222;
    idxbxe_0[223] = 223;
    idxbxe_0[224] = 224;
    idxbxe_0[225] = 225;
    idxbxe_0[226] = 226;
    idxbxe_0[227] = 227;
    idxbxe_0[228] = 228;
    idxbxe_0[229] = 229;
    idxbxe_0[230] = 230;
    idxbxe_0[231] = 231;
    idxbxe_0[232] = 232;
    idxbxe_0[233] = 233;
    idxbxe_0[234] = 234;
    idxbxe_0[235] = 235;
    idxbxe_0[236] = 236;
    idxbxe_0[237] = 237;
    idxbxe_0[238] = 238;
    idxbxe_0[239] = 239;
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, 0, "idxbxe", idxbxe_0);
    free(idxbxe_0);

    /* constraints that are the same for initial and intermediate */
    // u
    int* idxbu = malloc(NBU * sizeof(int));
    
    idxbu[0] = 0;
    double* lubu = calloc(2*NBU, sizeof(double));
    double* lbu = lubu;
    double* ubu = lubu + NBU;
    
    lbu[0] = -0.3490658504;
    ubu[0] = 0.3490658504;

    for (int i = 0; i < N; i++)
    {
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "idxbu", idxbu);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "lbu", lbu);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "ubu", ubu);
    }
    free(idxbu);
    free(lubu);








    // x
    int* idxbx = malloc(NBX * sizeof(int));
    
    idxbx[0] = 0;
    idxbx[1] = 1;
    idxbx[2] = 2;
    idxbx[3] = 3;
    idxbx[4] = 4;
    idxbx[5] = 5;
    idxbx[6] = 6;
    idxbx[7] = 7;
    idxbx[8] = 8;
    idxbx[9] = 9;
    idxbx[10] = 10;
    idxbx[11] = 11;
    idxbx[12] = 12;
    idxbx[13] = 13;
    idxbx[14] = 14;
    idxbx[15] = 15;
    idxbx[16] = 16;
    idxbx[17] = 17;
    idxbx[18] = 18;
    idxbx[19] = 19;
    idxbx[20] = 20;
    idxbx[21] = 21;
    idxbx[22] = 22;
    idxbx[23] = 23;
    idxbx[24] = 24;
    idxbx[25] = 25;
    idxbx[26] = 26;
    idxbx[27] = 27;
    idxbx[28] = 28;
    idxbx[29] = 29;
    idxbx[30] = 30;
    idxbx[31] = 31;
    idxbx[32] = 32;
    idxbx[33] = 33;
    idxbx[34] = 34;
    idxbx[35] = 35;
    idxbx[36] = 36;
    idxbx[37] = 37;
    idxbx[38] = 38;
    idxbx[39] = 39;
    idxbx[40] = 40;
    idxbx[41] = 41;
    idxbx[42] = 42;
    idxbx[43] = 43;
    idxbx[44] = 44;
    idxbx[45] = 45;
    idxbx[46] = 46;
    idxbx[47] = 47;
    idxbx[48] = 48;
    idxbx[49] = 49;
    idxbx[50] = 50;
    idxbx[51] = 51;
    idxbx[52] = 52;
    idxbx[53] = 53;
    idxbx[54] = 54;
    idxbx[55] = 55;
    idxbx[56] = 56;
    idxbx[57] = 57;
    idxbx[58] = 58;
    idxbx[59] = 59;
    idxbx[60] = 60;
    idxbx[61] = 61;
    idxbx[62] = 62;
    idxbx[63] = 63;
    idxbx[64] = 64;
    idxbx[65] = 65;
    idxbx[66] = 66;
    idxbx[67] = 67;
    idxbx[68] = 68;
    idxbx[69] = 69;
    idxbx[70] = 70;
    idxbx[71] = 71;
    idxbx[72] = 72;
    idxbx[73] = 73;
    idxbx[74] = 74;
    idxbx[75] = 75;
    idxbx[76] = 76;
    idxbx[77] = 77;
    idxbx[78] = 78;
    idxbx[79] = 79;
    idxbx[80] = 80;
    idxbx[81] = 81;
    idxbx[82] = 82;
    idxbx[83] = 83;
    idxbx[84] = 84;
    idxbx[85] = 85;
    idxbx[86] = 86;
    idxbx[87] = 87;
    idxbx[88] = 88;
    idxbx[89] = 89;
    idxbx[90] = 90;
    idxbx[91] = 91;
    idxbx[92] = 92;
    idxbx[93] = 93;
    idxbx[94] = 94;
    idxbx[95] = 95;
    idxbx[96] = 96;
    idxbx[97] = 97;
    idxbx[98] = 98;
    idxbx[99] = 99;
    idxbx[100] = 100;
    idxbx[101] = 101;
    idxbx[102] = 102;
    idxbx[103] = 103;
    idxbx[104] = 104;
    idxbx[105] = 105;
    idxbx[106] = 106;
    idxbx[107] = 107;
    idxbx[108] = 108;
    idxbx[109] = 109;
    idxbx[110] = 110;
    idxbx[111] = 111;
    idxbx[112] = 112;
    idxbx[113] = 113;
    idxbx[114] = 114;
    idxbx[115] = 115;
    idxbx[116] = 116;
    idxbx[117] = 117;
    idxbx[118] = 118;
    idxbx[119] = 119;
    idxbx[120] = 120;
    idxbx[121] = 121;
    idxbx[122] = 122;
    idxbx[123] = 123;
    idxbx[124] = 124;
    idxbx[125] = 125;
    idxbx[126] = 126;
    idxbx[127] = 127;
    idxbx[128] = 128;
    idxbx[129] = 129;
    idxbx[130] = 130;
    idxbx[131] = 131;
    idxbx[132] = 132;
    idxbx[133] = 133;
    idxbx[134] = 134;
    idxbx[135] = 135;
    idxbx[136] = 136;
    idxbx[137] = 137;
    idxbx[138] = 138;
    idxbx[139] = 139;
    idxbx[140] = 140;
    idxbx[141] = 141;
    idxbx[142] = 142;
    idxbx[143] = 143;
    idxbx[144] = 144;
    idxbx[145] = 145;
    idxbx[146] = 146;
    idxbx[147] = 147;
    idxbx[148] = 148;
    idxbx[149] = 149;
    idxbx[150] = 150;
    idxbx[151] = 151;
    idxbx[152] = 152;
    idxbx[153] = 153;
    idxbx[154] = 154;
    idxbx[155] = 155;
    idxbx[156] = 156;
    idxbx[157] = 157;
    idxbx[158] = 158;
    idxbx[159] = 159;
    idxbx[160] = 160;
    idxbx[161] = 161;
    idxbx[162] = 162;
    idxbx[163] = 163;
    idxbx[164] = 164;
    idxbx[165] = 165;
    idxbx[166] = 166;
    idxbx[167] = 167;
    idxbx[168] = 168;
    idxbx[169] = 169;
    idxbx[170] = 170;
    idxbx[171] = 171;
    idxbx[172] = 172;
    idxbx[173] = 173;
    idxbx[174] = 174;
    idxbx[175] = 175;
    idxbx[176] = 176;
    idxbx[177] = 177;
    idxbx[178] = 178;
    idxbx[179] = 179;
    idxbx[180] = 180;
    idxbx[181] = 181;
    idxbx[182] = 182;
    idxbx[183] = 183;
    idxbx[184] = 184;
    idxbx[185] = 185;
    idxbx[186] = 186;
    idxbx[187] = 187;
    idxbx[188] = 188;
    idxbx[189] = 189;
    idxbx[190] = 190;
    idxbx[191] = 191;
    idxbx[192] = 192;
    idxbx[193] = 193;
    idxbx[194] = 194;
    idxbx[195] = 195;
    idxbx[196] = 196;
    idxbx[197] = 197;
    idxbx[198] = 198;
    idxbx[199] = 199;
    idxbx[200] = 200;
    idxbx[201] = 201;
    idxbx[202] = 202;
    idxbx[203] = 203;
    idxbx[204] = 204;
    idxbx[205] = 205;
    idxbx[206] = 206;
    idxbx[207] = 207;
    idxbx[208] = 208;
    idxbx[209] = 209;
    idxbx[210] = 210;
    idxbx[211] = 211;
    idxbx[212] = 212;
    idxbx[213] = 213;
    idxbx[214] = 214;
    idxbx[215] = 215;
    idxbx[216] = 216;
    idxbx[217] = 217;
    idxbx[218] = 218;
    idxbx[219] = 219;
    idxbx[220] = 220;
    idxbx[221] = 221;
    idxbx[222] = 222;
    idxbx[223] = 223;
    idxbx[224] = 224;
    idxbx[225] = 225;
    idxbx[226] = 226;
    idxbx[227] = 227;
    idxbx[228] = 228;
    idxbx[229] = 229;
    idxbx[230] = 230;
    idxbx[231] = 231;
    idxbx[232] = 232;
    idxbx[233] = 233;
    idxbx[234] = 234;
    idxbx[235] = 235;
    idxbx[236] = 236;
    idxbx[237] = 237;
    idxbx[238] = 238;
    idxbx[239] = 239;
    double* lubx = calloc(2*NBX, sizeof(double));
    double* lbx = lubx;
    double* ubx = lubx + NBX;
    
    lbx[0] = -1;
    ubx[0] = 1;
    lbx[1] = -3;
    ubx[1] = 3;
    lbx[2] = -3;
    ubx[2] = 3;
    lbx[3] = -1;
    ubx[3] = 1;
    lbx[4] = -3;
    ubx[4] = 3;
    lbx[5] = -3;
    ubx[5] = 3;
    lbx[6] = -1;
    ubx[6] = 1;
    lbx[7] = -3;
    ubx[7] = 3;
    lbx[8] = -3;
    ubx[8] = 3;
    lbx[9] = -1;
    ubx[9] = 1;
    lbx[10] = -3;
    ubx[10] = 3;
    lbx[11] = -3;
    ubx[11] = 3;
    lbx[12] = -1;
    ubx[12] = 1;
    lbx[13] = -3;
    ubx[13] = 3;
    lbx[14] = -3;
    ubx[14] = 3;
    lbx[15] = -1;
    ubx[15] = 1;
    lbx[16] = -3;
    ubx[16] = 3;
    lbx[17] = -3;
    ubx[17] = 3;
    lbx[18] = -1;
    ubx[18] = 1;
    lbx[19] = -3;
    ubx[19] = 3;
    lbx[20] = -3;
    ubx[20] = 3;
    lbx[21] = -1;
    ubx[21] = 1;
    lbx[22] = -3;
    ubx[22] = 3;
    lbx[23] = -3;
    ubx[23] = 3;
    lbx[24] = -1;
    ubx[24] = 1;
    lbx[25] = -3;
    ubx[25] = 3;
    lbx[26] = -3;
    ubx[26] = 3;
    lbx[27] = -1;
    ubx[27] = 1;
    lbx[28] = -3;
    ubx[28] = 3;
    lbx[29] = -3;
    ubx[29] = 3;
    lbx[30] = -1;
    ubx[30] = 1;
    lbx[31] = -3;
    ubx[31] = 3;
    lbx[32] = -3;
    ubx[32] = 3;
    lbx[33] = -1;
    ubx[33] = 1;
    lbx[34] = -3;
    ubx[34] = 3;
    lbx[35] = -3;
    ubx[35] = 3;
    lbx[36] = -1;
    ubx[36] = 1;
    lbx[37] = -3;
    ubx[37] = 3;
    lbx[38] = -3;
    ubx[38] = 3;
    lbx[39] = -1;
    ubx[39] = 1;
    lbx[40] = -3;
    ubx[40] = 3;
    lbx[41] = -3;
    ubx[41] = 3;
    lbx[42] = -1;
    ubx[42] = 1;
    lbx[43] = -3;
    ubx[43] = 3;
    lbx[44] = -3;
    ubx[44] = 3;
    lbx[45] = -1;
    ubx[45] = 1;
    lbx[46] = -3;
    ubx[46] = 3;
    lbx[47] = -3;
    ubx[47] = 3;
    lbx[48] = -1;
    ubx[48] = 1;
    lbx[49] = -3;
    ubx[49] = 3;
    lbx[50] = -3;
    ubx[50] = 3;
    lbx[51] = -1;
    ubx[51] = 1;
    lbx[52] = -3;
    ubx[52] = 3;
    lbx[53] = -3;
    ubx[53] = 3;
    lbx[54] = -1;
    ubx[54] = 1;
    lbx[55] = -3;
    ubx[55] = 3;
    lbx[56] = -3;
    ubx[56] = 3;
    lbx[57] = -1;
    ubx[57] = 1;
    lbx[58] = -3;
    ubx[58] = 3;
    lbx[59] = -3;
    ubx[59] = 3;
    lbx[60] = -1;
    ubx[60] = 1;
    lbx[61] = -3;
    ubx[61] = 3;
    lbx[62] = -3;
    ubx[62] = 3;
    lbx[63] = -1;
    ubx[63] = 1;
    lbx[64] = -3;
    ubx[64] = 3;
    lbx[65] = -3;
    ubx[65] = 3;
    lbx[66] = -1;
    ubx[66] = 1;
    lbx[67] = -3;
    ubx[67] = 3;
    lbx[68] = -3;
    ubx[68] = 3;
    lbx[69] = -1;
    ubx[69] = 1;
    lbx[70] = -3;
    ubx[70] = 3;
    lbx[71] = -3;
    ubx[71] = 3;
    lbx[72] = -1;
    ubx[72] = 1;
    lbx[73] = -3;
    ubx[73] = 3;
    lbx[74] = -3;
    ubx[74] = 3;
    lbx[75] = -1;
    ubx[75] = 1;
    lbx[76] = -3;
    ubx[76] = 3;
    lbx[77] = -3;
    ubx[77] = 3;
    lbx[78] = -1;
    ubx[78] = 1;
    lbx[79] = -3;
    ubx[79] = 3;
    lbx[80] = -3;
    ubx[80] = 3;
    lbx[81] = -1;
    ubx[81] = 1;
    lbx[82] = -3;
    ubx[82] = 3;
    lbx[83] = -3;
    ubx[83] = 3;
    lbx[84] = -1;
    ubx[84] = 1;
    lbx[85] = -3;
    ubx[85] = 3;
    lbx[86] = -3;
    ubx[86] = 3;
    lbx[87] = -1;
    ubx[87] = 1;
    lbx[88] = -3;
    ubx[88] = 3;
    lbx[89] = -3;
    ubx[89] = 3;
    lbx[90] = -1;
    ubx[90] = 1;
    lbx[91] = -3;
    ubx[91] = 3;
    lbx[92] = -3;
    ubx[92] = 3;
    lbx[93] = -1;
    ubx[93] = 1;
    lbx[94] = -3;
    ubx[94] = 3;
    lbx[95] = -3;
    ubx[95] = 3;
    lbx[96] = -1;
    ubx[96] = 1;
    lbx[97] = -3;
    ubx[97] = 3;
    lbx[98] = -3;
    ubx[98] = 3;
    lbx[99] = -1;
    ubx[99] = 1;
    lbx[100] = -3;
    ubx[100] = 3;
    lbx[101] = -3;
    ubx[101] = 3;
    lbx[102] = -1;
    ubx[102] = 1;
    lbx[103] = -3;
    ubx[103] = 3;
    lbx[104] = -3;
    ubx[104] = 3;
    lbx[105] = -1;
    ubx[105] = 1;
    lbx[106] = -3;
    ubx[106] = 3;
    lbx[107] = -3;
    ubx[107] = 3;
    lbx[108] = -1;
    ubx[108] = 1;
    lbx[109] = -3;
    ubx[109] = 3;
    lbx[110] = -3;
    ubx[110] = 3;
    lbx[111] = -1;
    ubx[111] = 1;
    lbx[112] = -3;
    ubx[112] = 3;
    lbx[113] = -3;
    ubx[113] = 3;
    lbx[114] = -1;
    ubx[114] = 1;
    lbx[115] = -3;
    ubx[115] = 3;
    lbx[116] = -3;
    ubx[116] = 3;
    lbx[117] = -1;
    ubx[117] = 1;
    lbx[118] = -3;
    ubx[118] = 3;
    lbx[119] = -3;
    ubx[119] = 3;
    lbx[120] = -1;
    ubx[120] = 1;
    lbx[121] = -3;
    ubx[121] = 3;
    lbx[122] = -3;
    ubx[122] = 3;
    lbx[123] = -1;
    ubx[123] = 1;
    lbx[124] = -3;
    ubx[124] = 3;
    lbx[125] = -3;
    ubx[125] = 3;
    lbx[126] = -1;
    ubx[126] = 1;
    lbx[127] = -3;
    ubx[127] = 3;
    lbx[128] = -3;
    ubx[128] = 3;
    lbx[129] = -1;
    ubx[129] = 1;
    lbx[130] = -3;
    ubx[130] = 3;
    lbx[131] = -3;
    ubx[131] = 3;
    lbx[132] = -1;
    ubx[132] = 1;
    lbx[133] = -3;
    ubx[133] = 3;
    lbx[134] = -3;
    ubx[134] = 3;
    lbx[135] = -1;
    ubx[135] = 1;
    lbx[136] = -3;
    ubx[136] = 3;
    lbx[137] = -3;
    ubx[137] = 3;
    lbx[138] = -1;
    ubx[138] = 1;
    lbx[139] = -3;
    ubx[139] = 3;
    lbx[140] = -3;
    ubx[140] = 3;
    lbx[141] = -1;
    ubx[141] = 1;
    lbx[142] = -3;
    ubx[142] = 3;
    lbx[143] = -3;
    ubx[143] = 3;
    lbx[144] = -1;
    ubx[144] = 1;
    lbx[145] = -3;
    ubx[145] = 3;
    lbx[146] = -3;
    ubx[146] = 3;
    lbx[147] = -1;
    ubx[147] = 1;
    lbx[148] = -3;
    ubx[148] = 3;
    lbx[149] = -3;
    ubx[149] = 3;
    lbx[150] = -1;
    ubx[150] = 1;
    lbx[151] = -3;
    ubx[151] = 3;
    lbx[152] = -3;
    ubx[152] = 3;
    lbx[153] = -1;
    ubx[153] = 1;
    lbx[154] = -3;
    ubx[154] = 3;
    lbx[155] = -3;
    ubx[155] = 3;
    lbx[156] = -1;
    ubx[156] = 1;
    lbx[157] = -3;
    ubx[157] = 3;
    lbx[158] = -3;
    ubx[158] = 3;
    lbx[159] = -1;
    ubx[159] = 1;
    lbx[160] = -3;
    ubx[160] = 3;
    lbx[161] = -3;
    ubx[161] = 3;
    lbx[162] = -1;
    ubx[162] = 1;
    lbx[163] = -3;
    ubx[163] = 3;
    lbx[164] = -3;
    ubx[164] = 3;
    lbx[165] = -1;
    ubx[165] = 1;
    lbx[166] = -3;
    ubx[166] = 3;
    lbx[167] = -3;
    ubx[167] = 3;
    lbx[168] = -1;
    ubx[168] = 1;
    lbx[169] = -3;
    ubx[169] = 3;
    lbx[170] = -3;
    ubx[170] = 3;
    lbx[171] = -1;
    ubx[171] = 1;
    lbx[172] = -3;
    ubx[172] = 3;
    lbx[173] = -3;
    ubx[173] = 3;
    lbx[174] = -1;
    ubx[174] = 1;
    lbx[175] = -3;
    ubx[175] = 3;
    lbx[176] = -3;
    ubx[176] = 3;
    lbx[177] = -1;
    ubx[177] = 1;
    lbx[178] = -3;
    ubx[178] = 3;
    lbx[179] = -3;
    ubx[179] = 3;
    lbx[180] = -1;
    ubx[180] = 1;
    lbx[181] = -3;
    ubx[181] = 3;
    lbx[182] = -3;
    ubx[182] = 3;
    lbx[183] = -1;
    ubx[183] = 1;
    lbx[184] = -3;
    ubx[184] = 3;
    lbx[185] = -3;
    ubx[185] = 3;
    lbx[186] = -1;
    ubx[186] = 1;
    lbx[187] = -3;
    ubx[187] = 3;
    lbx[188] = -3;
    ubx[188] = 3;
    lbx[189] = -1;
    ubx[189] = 1;
    lbx[190] = -3;
    ubx[190] = 3;
    lbx[191] = -3;
    ubx[191] = 3;
    lbx[192] = -1;
    ubx[192] = 1;
    lbx[193] = -3;
    ubx[193] = 3;
    lbx[194] = -3;
    ubx[194] = 3;
    lbx[195] = -1;
    ubx[195] = 1;
    lbx[196] = -3;
    ubx[196] = 3;
    lbx[197] = -3;
    ubx[197] = 3;
    lbx[198] = -1;
    ubx[198] = 1;
    lbx[199] = -3;
    ubx[199] = 3;
    lbx[200] = -3;
    ubx[200] = 3;
    lbx[201] = -1;
    ubx[201] = 1;
    lbx[202] = -3;
    ubx[202] = 3;
    lbx[203] = -3;
    ubx[203] = 3;
    lbx[204] = -1;
    ubx[204] = 1;
    lbx[205] = -3;
    ubx[205] = 3;
    lbx[206] = -3;
    ubx[206] = 3;
    lbx[207] = -1;
    ubx[207] = 1;
    lbx[208] = -3;
    ubx[208] = 3;
    lbx[209] = -3;
    ubx[209] = 3;
    lbx[210] = -1;
    ubx[210] = 1;
    lbx[211] = -3;
    ubx[211] = 3;
    lbx[212] = -3;
    ubx[212] = 3;
    lbx[213] = -1;
    ubx[213] = 1;
    lbx[214] = -3;
    ubx[214] = 3;
    lbx[215] = -3;
    ubx[215] = 3;
    lbx[216] = -1;
    ubx[216] = 1;
    lbx[217] = -3;
    ubx[217] = 3;
    lbx[218] = -3;
    ubx[218] = 3;
    lbx[219] = -1;
    ubx[219] = 1;
    lbx[220] = -3;
    ubx[220] = 3;
    lbx[221] = -3;
    ubx[221] = 3;
    lbx[222] = -1;
    ubx[222] = 1;
    lbx[223] = -3;
    ubx[223] = 3;
    lbx[224] = -3;
    ubx[224] = 3;
    lbx[225] = -1;
    ubx[225] = 1;
    lbx[226] = -3;
    ubx[226] = 3;
    lbx[227] = -3;
    ubx[227] = 3;
    lbx[228] = -1;
    ubx[228] = 1;
    lbx[229] = -3;
    ubx[229] = 3;
    lbx[230] = -3;
    ubx[230] = 3;
    lbx[231] = -1;
    ubx[231] = 1;
    lbx[232] = -3;
    ubx[232] = 3;
    lbx[233] = -3;
    ubx[233] = 3;
    lbx[234] = -1;
    ubx[234] = 1;
    lbx[235] = -3;
    ubx[235] = 3;
    lbx[236] = -3;
    ubx[236] = 3;
    lbx[237] = -1;
    ubx[237] = 1;
    lbx[238] = -3;
    ubx[238] = 3;
    lbx[239] = -3;
    ubx[239] = 3;

    for (int i = 1; i < N; i++)
    {
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "idxbx", idxbx);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "lbx", lbx);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "ubx", ubx);
    }
    free(idxbx);
    free(lubx);




    // set up nonlinear constraints for stage 0 to N-1
    double* luh = calloc(2*NH, sizeof(double));
    double* lh = luh;
    double* uh = luh + NH;

    
    lh[0] = -1;
    lh[1] = -3;
    lh[2] = -3;
    lh[3] = -1;
    lh[4] = -3;
    lh[5] = -3;
    lh[6] = -1;
    lh[7] = -3;
    lh[8] = -3;
    lh[9] = -1;
    lh[10] = -3;
    lh[11] = -3;
    lh[12] = -1;
    lh[13] = -3;
    lh[14] = -3;
    lh[15] = -1;
    lh[16] = -3;
    lh[17] = -3;
    lh[18] = -1;
    lh[19] = -3;
    lh[20] = -3;
    lh[21] = -1;
    lh[22] = -3;
    lh[23] = -3;
    lh[24] = -1;
    lh[25] = -3;
    lh[26] = -3;
    lh[27] = -1;
    lh[28] = -3;
    lh[29] = -3;
    lh[30] = -1;
    lh[31] = -3;
    lh[32] = -3;
    lh[33] = -1;
    lh[34] = -3;
    lh[35] = -3;
    lh[36] = -1;
    lh[37] = -3;
    lh[38] = -3;
    lh[39] = -1;
    lh[40] = -3;
    lh[41] = -3;
    lh[42] = -1;
    lh[43] = -3;
    lh[44] = -3;
    lh[45] = -1;
    lh[46] = -3;
    lh[47] = -3;
    lh[48] = -1;
    lh[49] = -3;
    lh[50] = -3;
    lh[51] = -1;
    lh[52] = -3;
    lh[53] = -3;
    lh[54] = -1;
    lh[55] = -3;
    lh[56] = -3;
    lh[57] = -1;
    lh[58] = -3;
    lh[59] = -3;
    lh[60] = -1;
    lh[61] = -3;
    lh[62] = -3;
    lh[63] = -1;
    lh[64] = -3;
    lh[65] = -3;
    lh[66] = -1;
    lh[67] = -3;
    lh[68] = -3;
    lh[69] = -1;
    lh[70] = -3;
    lh[71] = -3;
    lh[72] = -1;
    lh[73] = -3;
    lh[74] = -3;
    lh[75] = -1;
    lh[76] = -3;
    lh[77] = -3;
    lh[78] = -1;
    lh[79] = -3;
    lh[80] = -3;
    lh[81] = -1;
    lh[82] = -3;
    lh[83] = -3;
    lh[84] = -1;
    lh[85] = -3;
    lh[86] = -3;
    lh[87] = -1;
    lh[88] = -3;
    lh[89] = -3;
    lh[90] = -1;
    lh[91] = -3;
    lh[92] = -3;
    lh[93] = -1;
    lh[94] = -3;
    lh[95] = -3;
    lh[96] = -1;
    lh[97] = -3;
    lh[98] = -3;
    lh[99] = -1;
    lh[100] = -3;
    lh[101] = -3;
    lh[102] = -1;
    lh[103] = -3;
    lh[104] = -3;
    lh[105] = -1;
    lh[106] = -3;
    lh[107] = -3;
    lh[108] = -1;
    lh[109] = -3;
    lh[110] = -3;
    lh[111] = -1;
    lh[112] = -3;
    lh[113] = -3;
    lh[114] = -1;
    lh[115] = -3;
    lh[116] = -3;
    lh[117] = -1;
    lh[118] = -3;
    lh[119] = -3;
    lh[120] = -1;
    lh[121] = -3;
    lh[122] = -3;
    lh[123] = -1;
    lh[124] = -3;
    lh[125] = -3;
    lh[126] = -1;
    lh[127] = -3;
    lh[128] = -3;
    lh[129] = -1;
    lh[130] = -3;
    lh[131] = -3;
    lh[132] = -1;
    lh[133] = -3;
    lh[134] = -3;
    lh[135] = -1;
    lh[136] = -3;
    lh[137] = -3;
    lh[138] = -1;
    lh[139] = -3;
    lh[140] = -3;
    lh[141] = -1;
    lh[142] = -3;
    lh[143] = -3;
    lh[144] = -1;
    lh[145] = -3;
    lh[146] = -3;
    lh[147] = -1;
    lh[148] = -3;
    lh[149] = -3;
    lh[150] = -1;
    lh[151] = -3;
    lh[152] = -3;
    lh[153] = -1;
    lh[154] = -3;
    lh[155] = -3;
    lh[156] = -1;
    lh[157] = -3;
    lh[158] = -3;
    lh[159] = -1;
    lh[160] = -3;
    lh[161] = -3;
    lh[162] = -1;
    lh[163] = -3;
    lh[164] = -3;
    lh[165] = -1;
    lh[166] = -3;
    lh[167] = -3;
    lh[168] = -1;
    lh[169] = -3;
    lh[170] = -3;
    lh[171] = -1;
    lh[172] = -3;
    lh[173] = -3;
    lh[174] = -1;
    lh[175] = -3;
    lh[176] = -3;
    lh[177] = -1;
    lh[178] = -3;
    lh[179] = -3;
    lh[180] = -1;
    lh[181] = -3;
    lh[182] = -3;
    lh[183] = -1;
    lh[184] = -3;
    lh[185] = -3;
    lh[186] = -1;
    lh[187] = -3;
    lh[188] = -3;
    lh[189] = -1;
    lh[190] = -3;
    lh[191] = -3;
    lh[192] = -1;
    lh[193] = -3;
    lh[194] = -3;
    lh[195] = -1;
    lh[196] = -3;
    lh[197] = -3;
    lh[198] = -1;
    lh[199] = -3;
    lh[200] = -3;
    lh[201] = -1;
    lh[202] = -3;
    lh[203] = -3;
    lh[204] = -1;
    lh[205] = -3;
    lh[206] = -3;
    lh[207] = -1;
    lh[208] = -3;
    lh[209] = -3;
    lh[210] = -1;
    lh[211] = -3;
    lh[212] = -3;
    lh[213] = -1;
    lh[214] = -3;
    lh[215] = -3;
    lh[216] = -1;
    lh[217] = -3;
    lh[218] = -3;
    lh[219] = -1;
    lh[220] = -3;
    lh[221] = -3;
    lh[222] = -1;
    lh[223] = -3;
    lh[224] = -3;
    lh[225] = -1;
    lh[226] = -3;
    lh[227] = -3;
    lh[228] = -1;
    lh[229] = -3;
    lh[230] = -3;
    lh[231] = -1;
    lh[232] = -3;
    lh[233] = -3;
    lh[234] = -1;
    lh[235] = -3;
    lh[236] = -3;
    lh[237] = -1;
    lh[238] = -3;
    lh[239] = -3;
    lh[240] = -1;
    lh[241] = -3;
    lh[242] = -3;
    lh[243] = -1;
    lh[244] = -3;
    lh[245] = -3;
    lh[246] = -1;
    lh[247] = -3;
    lh[248] = -3;
    lh[249] = -1;
    lh[250] = -3;
    lh[251] = -3;
    lh[252] = -1;
    lh[253] = -3;
    lh[254] = -3;
    lh[255] = -1;
    lh[256] = -3;
    lh[257] = -3;
    lh[258] = -1;
    lh[259] = -3;
    lh[260] = -3;
    lh[261] = -1;
    lh[262] = -3;
    lh[263] = -3;
    lh[264] = -1;
    lh[265] = -3;
    lh[266] = -3;
    lh[267] = -1;
    lh[268] = -3;
    lh[269] = -3;
    lh[270] = -1;
    lh[271] = -3;
    lh[272] = -3;
    lh[273] = -1;
    lh[274] = -3;
    lh[275] = -3;
    lh[276] = -1;
    lh[277] = -3;
    lh[278] = -3;
    lh[279] = -1;
    lh[280] = -3;
    lh[281] = -3;
    lh[282] = -1;
    lh[283] = -3;
    lh[284] = -3;
    lh[285] = -1;
    lh[286] = -3;
    lh[287] = -3;
    lh[288] = -1;
    lh[289] = -3;
    lh[290] = -3;
    lh[291] = -1;
    lh[292] = -3;
    lh[293] = -3;
    lh[294] = -1;
    lh[295] = -3;
    lh[296] = -3;
    lh[297] = -1;
    lh[298] = -3;
    lh[299] = -3;
    lh[300] = -1;
    lh[301] = -3;
    lh[302] = -3;
    lh[303] = -1;
    lh[304] = -3;
    lh[305] = -3;
    lh[306] = -1;
    lh[307] = -3;
    lh[308] = -3;
    lh[309] = -1;
    lh[310] = -3;
    lh[311] = -3;
    lh[312] = -1;
    lh[313] = -3;
    lh[314] = -3;
    lh[315] = -1;
    lh[316] = -3;
    lh[317] = -3;
    lh[318] = -1;
    lh[319] = -3;
    lh[320] = -3;
    lh[321] = -1;
    lh[322] = -3;
    lh[323] = -3;
    lh[324] = -1;
    lh[325] = -3;
    lh[326] = -3;
    lh[327] = -1;
    lh[328] = -3;
    lh[329] = -3;
    lh[330] = -1;
    lh[331] = -3;
    lh[332] = -3;
    lh[333] = -1;
    lh[334] = -3;
    lh[335] = -3;
    lh[336] = -1;
    lh[337] = -3;
    lh[338] = -3;
    lh[339] = -1;
    lh[340] = -3;
    lh[341] = -3;
    lh[342] = -1;
    lh[343] = -3;
    lh[344] = -3;
    lh[345] = -1;
    lh[346] = -3;
    lh[347] = -3;
    lh[348] = -1;
    lh[349] = -3;
    lh[350] = -3;
    lh[351] = -1;
    lh[352] = -3;
    lh[353] = -3;
    lh[354] = -1;
    lh[355] = -3;
    lh[356] = -3;
    lh[357] = -1;
    lh[358] = -3;
    lh[359] = -3;
    lh[360] = -1;
    lh[361] = -3;
    lh[362] = -3;
    lh[363] = -1;
    lh[364] = -3;
    lh[365] = -3;
    lh[366] = -1;
    lh[367] = -3;
    lh[368] = -3;
    lh[369] = -1;
    lh[370] = -3;
    lh[371] = -3;
    lh[372] = -1;
    lh[373] = -3;
    lh[374] = -3;
    lh[375] = -1;
    lh[376] = -3;
    lh[377] = -3;
    lh[378] = -1;
    lh[379] = -3;
    lh[380] = -3;
    lh[381] = -1;
    lh[382] = -3;
    lh[383] = -3;
    lh[384] = -1;
    lh[385] = -3;
    lh[386] = -3;
    lh[387] = -1;
    lh[388] = -3;
    lh[389] = -3;
    lh[390] = -1;
    lh[391] = -3;
    lh[392] = -3;
    lh[393] = -1;
    lh[394] = -3;
    lh[395] = -3;
    lh[396] = -1;
    lh[397] = -3;
    lh[398] = -3;
    lh[399] = -1;
    lh[400] = -3;
    lh[401] = -3;
    lh[402] = -1;
    lh[403] = -3;
    lh[404] = -3;
    lh[405] = -1;
    lh[406] = -3;
    lh[407] = -3;
    lh[408] = -1;
    lh[409] = -3;
    lh[410] = -3;
    lh[411] = -1;
    lh[412] = -3;
    lh[413] = -3;
    lh[414] = -1;
    lh[415] = -3;
    lh[416] = -3;
    lh[417] = -1;
    lh[418] = -3;
    lh[419] = -3;
    lh[420] = -1;
    lh[421] = -3;
    lh[422] = -3;
    lh[423] = -1;
    lh[424] = -3;
    lh[425] = -3;
    lh[426] = -1;
    lh[427] = -3;
    lh[428] = -3;
    lh[429] = -1;
    lh[430] = -3;
    lh[431] = -3;
    lh[432] = -1;
    lh[433] = -3;
    lh[434] = -3;
    lh[435] = -1;
    lh[436] = -3;
    lh[437] = -3;
    lh[438] = -1;
    lh[439] = -3;
    lh[440] = -3;
    lh[441] = -1;
    lh[442] = -3;
    lh[443] = -3;
    lh[444] = -1;
    lh[445] = -3;
    lh[446] = -3;
    lh[447] = -1;
    lh[448] = -3;
    lh[449] = -3;
    lh[450] = -1;
    lh[451] = -3;
    lh[452] = -3;
    lh[453] = -1;
    lh[454] = -3;
    lh[455] = -3;
    lh[456] = -1;
    lh[457] = -3;
    lh[458] = -3;
    lh[459] = -1;
    lh[460] = -3;
    lh[461] = -3;
    lh[462] = -1;
    lh[463] = -3;
    lh[464] = -3;
    lh[465] = -1;
    lh[466] = -3;
    lh[467] = -3;
    lh[468] = -1;
    lh[469] = -3;
    lh[470] = -3;
    lh[471] = -1;
    lh[472] = -3;
    lh[473] = -3;
    lh[474] = -1;
    lh[475] = -3;
    lh[476] = -3;
    lh[477] = -1;
    lh[478] = -3;
    lh[479] = -3;

    
    uh[0] = 1;
    uh[1] = 3;
    uh[2] = 3;
    uh[3] = 1;
    uh[4] = 3;
    uh[5] = 3;
    uh[6] = 1;
    uh[7] = 3;
    uh[8] = 3;
    uh[9] = 1;
    uh[10] = 3;
    uh[11] = 3;
    uh[12] = 1;
    uh[13] = 3;
    uh[14] = 3;
    uh[15] = 1;
    uh[16] = 3;
    uh[17] = 3;
    uh[18] = 1;
    uh[19] = 3;
    uh[20] = 3;
    uh[21] = 1;
    uh[22] = 3;
    uh[23] = 3;
    uh[24] = 1;
    uh[25] = 3;
    uh[26] = 3;
    uh[27] = 1;
    uh[28] = 3;
    uh[29] = 3;
    uh[30] = 1;
    uh[31] = 3;
    uh[32] = 3;
    uh[33] = 1;
    uh[34] = 3;
    uh[35] = 3;
    uh[36] = 1;
    uh[37] = 3;
    uh[38] = 3;
    uh[39] = 1;
    uh[40] = 3;
    uh[41] = 3;
    uh[42] = 1;
    uh[43] = 3;
    uh[44] = 3;
    uh[45] = 1;
    uh[46] = 3;
    uh[47] = 3;
    uh[48] = 1;
    uh[49] = 3;
    uh[50] = 3;
    uh[51] = 1;
    uh[52] = 3;
    uh[53] = 3;
    uh[54] = 1;
    uh[55] = 3;
    uh[56] = 3;
    uh[57] = 1;
    uh[58] = 3;
    uh[59] = 3;
    uh[60] = 1;
    uh[61] = 3;
    uh[62] = 3;
    uh[63] = 1;
    uh[64] = 3;
    uh[65] = 3;
    uh[66] = 1;
    uh[67] = 3;
    uh[68] = 3;
    uh[69] = 1;
    uh[70] = 3;
    uh[71] = 3;
    uh[72] = 1;
    uh[73] = 3;
    uh[74] = 3;
    uh[75] = 1;
    uh[76] = 3;
    uh[77] = 3;
    uh[78] = 1;
    uh[79] = 3;
    uh[80] = 3;
    uh[81] = 1;
    uh[82] = 3;
    uh[83] = 3;
    uh[84] = 1;
    uh[85] = 3;
    uh[86] = 3;
    uh[87] = 1;
    uh[88] = 3;
    uh[89] = 3;
    uh[90] = 1;
    uh[91] = 3;
    uh[92] = 3;
    uh[93] = 1;
    uh[94] = 3;
    uh[95] = 3;
    uh[96] = 1;
    uh[97] = 3;
    uh[98] = 3;
    uh[99] = 1;
    uh[100] = 3;
    uh[101] = 3;
    uh[102] = 1;
    uh[103] = 3;
    uh[104] = 3;
    uh[105] = 1;
    uh[106] = 3;
    uh[107] = 3;
    uh[108] = 1;
    uh[109] = 3;
    uh[110] = 3;
    uh[111] = 1;
    uh[112] = 3;
    uh[113] = 3;
    uh[114] = 1;
    uh[115] = 3;
    uh[116] = 3;
    uh[117] = 1;
    uh[118] = 3;
    uh[119] = 3;
    uh[120] = 1;
    uh[121] = 3;
    uh[122] = 3;
    uh[123] = 1;
    uh[124] = 3;
    uh[125] = 3;
    uh[126] = 1;
    uh[127] = 3;
    uh[128] = 3;
    uh[129] = 1;
    uh[130] = 3;
    uh[131] = 3;
    uh[132] = 1;
    uh[133] = 3;
    uh[134] = 3;
    uh[135] = 1;
    uh[136] = 3;
    uh[137] = 3;
    uh[138] = 1;
    uh[139] = 3;
    uh[140] = 3;
    uh[141] = 1;
    uh[142] = 3;
    uh[143] = 3;
    uh[144] = 1;
    uh[145] = 3;
    uh[146] = 3;
    uh[147] = 1;
    uh[148] = 3;
    uh[149] = 3;
    uh[150] = 1;
    uh[151] = 3;
    uh[152] = 3;
    uh[153] = 1;
    uh[154] = 3;
    uh[155] = 3;
    uh[156] = 1;
    uh[157] = 3;
    uh[158] = 3;
    uh[159] = 1;
    uh[160] = 3;
    uh[161] = 3;
    uh[162] = 1;
    uh[163] = 3;
    uh[164] = 3;
    uh[165] = 1;
    uh[166] = 3;
    uh[167] = 3;
    uh[168] = 1;
    uh[169] = 3;
    uh[170] = 3;
    uh[171] = 1;
    uh[172] = 3;
    uh[173] = 3;
    uh[174] = 1;
    uh[175] = 3;
    uh[176] = 3;
    uh[177] = 1;
    uh[178] = 3;
    uh[179] = 3;
    uh[180] = 1;
    uh[181] = 3;
    uh[182] = 3;
    uh[183] = 1;
    uh[184] = 3;
    uh[185] = 3;
    uh[186] = 1;
    uh[187] = 3;
    uh[188] = 3;
    uh[189] = 1;
    uh[190] = 3;
    uh[191] = 3;
    uh[192] = 1;
    uh[193] = 3;
    uh[194] = 3;
    uh[195] = 1;
    uh[196] = 3;
    uh[197] = 3;
    uh[198] = 1;
    uh[199] = 3;
    uh[200] = 3;
    uh[201] = 1;
    uh[202] = 3;
    uh[203] = 3;
    uh[204] = 1;
    uh[205] = 3;
    uh[206] = 3;
    uh[207] = 1;
    uh[208] = 3;
    uh[209] = 3;
    uh[210] = 1;
    uh[211] = 3;
    uh[212] = 3;
    uh[213] = 1;
    uh[214] = 3;
    uh[215] = 3;
    uh[216] = 1;
    uh[217] = 3;
    uh[218] = 3;
    uh[219] = 1;
    uh[220] = 3;
    uh[221] = 3;
    uh[222] = 1;
    uh[223] = 3;
    uh[224] = 3;
    uh[225] = 1;
    uh[226] = 3;
    uh[227] = 3;
    uh[228] = 1;
    uh[229] = 3;
    uh[230] = 3;
    uh[231] = 1;
    uh[232] = 3;
    uh[233] = 3;
    uh[234] = 1;
    uh[235] = 3;
    uh[236] = 3;
    uh[237] = 1;
    uh[238] = 3;
    uh[239] = 3;
    uh[240] = 1;
    uh[241] = 3;
    uh[242] = 3;
    uh[243] = 1;
    uh[244] = 3;
    uh[245] = 3;
    uh[246] = 1;
    uh[247] = 3;
    uh[248] = 3;
    uh[249] = 1;
    uh[250] = 3;
    uh[251] = 3;
    uh[252] = 1;
    uh[253] = 3;
    uh[254] = 3;
    uh[255] = 1;
    uh[256] = 3;
    uh[257] = 3;
    uh[258] = 1;
    uh[259] = 3;
    uh[260] = 3;
    uh[261] = 1;
    uh[262] = 3;
    uh[263] = 3;
    uh[264] = 1;
    uh[265] = 3;
    uh[266] = 3;
    uh[267] = 1;
    uh[268] = 3;
    uh[269] = 3;
    uh[270] = 1;
    uh[271] = 3;
    uh[272] = 3;
    uh[273] = 1;
    uh[274] = 3;
    uh[275] = 3;
    uh[276] = 1;
    uh[277] = 3;
    uh[278] = 3;
    uh[279] = 1;
    uh[280] = 3;
    uh[281] = 3;
    uh[282] = 1;
    uh[283] = 3;
    uh[284] = 3;
    uh[285] = 1;
    uh[286] = 3;
    uh[287] = 3;
    uh[288] = 1;
    uh[289] = 3;
    uh[290] = 3;
    uh[291] = 1;
    uh[292] = 3;
    uh[293] = 3;
    uh[294] = 1;
    uh[295] = 3;
    uh[296] = 3;
    uh[297] = 1;
    uh[298] = 3;
    uh[299] = 3;
    uh[300] = 1;
    uh[301] = 3;
    uh[302] = 3;
    uh[303] = 1;
    uh[304] = 3;
    uh[305] = 3;
    uh[306] = 1;
    uh[307] = 3;
    uh[308] = 3;
    uh[309] = 1;
    uh[310] = 3;
    uh[311] = 3;
    uh[312] = 1;
    uh[313] = 3;
    uh[314] = 3;
    uh[315] = 1;
    uh[316] = 3;
    uh[317] = 3;
    uh[318] = 1;
    uh[319] = 3;
    uh[320] = 3;
    uh[321] = 1;
    uh[322] = 3;
    uh[323] = 3;
    uh[324] = 1;
    uh[325] = 3;
    uh[326] = 3;
    uh[327] = 1;
    uh[328] = 3;
    uh[329] = 3;
    uh[330] = 1;
    uh[331] = 3;
    uh[332] = 3;
    uh[333] = 1;
    uh[334] = 3;
    uh[335] = 3;
    uh[336] = 1;
    uh[337] = 3;
    uh[338] = 3;
    uh[339] = 1;
    uh[340] = 3;
    uh[341] = 3;
    uh[342] = 1;
    uh[343] = 3;
    uh[344] = 3;
    uh[345] = 1;
    uh[346] = 3;
    uh[347] = 3;
    uh[348] = 1;
    uh[349] = 3;
    uh[350] = 3;
    uh[351] = 1;
    uh[352] = 3;
    uh[353] = 3;
    uh[354] = 1;
    uh[355] = 3;
    uh[356] = 3;
    uh[357] = 1;
    uh[358] = 3;
    uh[359] = 3;
    uh[360] = 1;
    uh[361] = 3;
    uh[362] = 3;
    uh[363] = 1;
    uh[364] = 3;
    uh[365] = 3;
    uh[366] = 1;
    uh[367] = 3;
    uh[368] = 3;
    uh[369] = 1;
    uh[370] = 3;
    uh[371] = 3;
    uh[372] = 1;
    uh[373] = 3;
    uh[374] = 3;
    uh[375] = 1;
    uh[376] = 3;
    uh[377] = 3;
    uh[378] = 1;
    uh[379] = 3;
    uh[380] = 3;
    uh[381] = 1;
    uh[382] = 3;
    uh[383] = 3;
    uh[384] = 1;
    uh[385] = 3;
    uh[386] = 3;
    uh[387] = 1;
    uh[388] = 3;
    uh[389] = 3;
    uh[390] = 1;
    uh[391] = 3;
    uh[392] = 3;
    uh[393] = 1;
    uh[394] = 3;
    uh[395] = 3;
    uh[396] = 1;
    uh[397] = 3;
    uh[398] = 3;
    uh[399] = 1;
    uh[400] = 3;
    uh[401] = 3;
    uh[402] = 1;
    uh[403] = 3;
    uh[404] = 3;
    uh[405] = 1;
    uh[406] = 3;
    uh[407] = 3;
    uh[408] = 1;
    uh[409] = 3;
    uh[410] = 3;
    uh[411] = 1;
    uh[412] = 3;
    uh[413] = 3;
    uh[414] = 1;
    uh[415] = 3;
    uh[416] = 3;
    uh[417] = 1;
    uh[418] = 3;
    uh[419] = 3;
    uh[420] = 1;
    uh[421] = 3;
    uh[422] = 3;
    uh[423] = 1;
    uh[424] = 3;
    uh[425] = 3;
    uh[426] = 1;
    uh[427] = 3;
    uh[428] = 3;
    uh[429] = 1;
    uh[430] = 3;
    uh[431] = 3;
    uh[432] = 1;
    uh[433] = 3;
    uh[434] = 3;
    uh[435] = 1;
    uh[436] = 3;
    uh[437] = 3;
    uh[438] = 1;
    uh[439] = 3;
    uh[440] = 3;
    uh[441] = 1;
    uh[442] = 3;
    uh[443] = 3;
    uh[444] = 1;
    uh[445] = 3;
    uh[446] = 3;
    uh[447] = 1;
    uh[448] = 3;
    uh[449] = 3;
    uh[450] = 1;
    uh[451] = 3;
    uh[452] = 3;
    uh[453] = 1;
    uh[454] = 3;
    uh[455] = 3;
    uh[456] = 1;
    uh[457] = 3;
    uh[458] = 3;
    uh[459] = 1;
    uh[460] = 3;
    uh[461] = 3;
    uh[462] = 1;
    uh[463] = 3;
    uh[464] = 3;
    uh[465] = 1;
    uh[466] = 3;
    uh[467] = 3;
    uh[468] = 1;
    uh[469] = 3;
    uh[470] = 3;
    uh[471] = 1;
    uh[472] = 3;
    uh[473] = 3;
    uh[474] = 1;
    uh[475] = 3;
    uh[476] = 3;
    uh[477] = 1;
    uh[478] = 3;
    uh[479] = 3;

    for (int i = 0; i < N; i++)
    {
        // nonlinear constraints for stages 0 to N-1
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "nl_constr_h_fun_jac",
                                      &capsule->nl_constr_h_fun_jac[i]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "nl_constr_h_fun",
                                      &capsule->nl_constr_h_fun[i]);
        
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "lh", lh);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, i, "uh", uh);
    }
    free(luh);



    /* terminal constraints */

    // set up bounds for last stage
    // x
    int* idxbx_e = malloc(NBXN * sizeof(int));
    
    idxbx_e[0] = 0;
    idxbx_e[1] = 1;
    idxbx_e[2] = 2;
    idxbx_e[3] = 3;
    idxbx_e[4] = 4;
    idxbx_e[5] = 5;
    idxbx_e[6] = 6;
    idxbx_e[7] = 7;
    idxbx_e[8] = 8;
    idxbx_e[9] = 9;
    idxbx_e[10] = 10;
    idxbx_e[11] = 11;
    idxbx_e[12] = 12;
    idxbx_e[13] = 13;
    idxbx_e[14] = 14;
    idxbx_e[15] = 15;
    idxbx_e[16] = 16;
    idxbx_e[17] = 17;
    idxbx_e[18] = 18;
    idxbx_e[19] = 19;
    idxbx_e[20] = 20;
    idxbx_e[21] = 21;
    idxbx_e[22] = 22;
    idxbx_e[23] = 23;
    idxbx_e[24] = 24;
    idxbx_e[25] = 25;
    idxbx_e[26] = 26;
    idxbx_e[27] = 27;
    idxbx_e[28] = 28;
    idxbx_e[29] = 29;
    idxbx_e[30] = 30;
    idxbx_e[31] = 31;
    idxbx_e[32] = 32;
    idxbx_e[33] = 33;
    idxbx_e[34] = 34;
    idxbx_e[35] = 35;
    idxbx_e[36] = 36;
    idxbx_e[37] = 37;
    idxbx_e[38] = 38;
    idxbx_e[39] = 39;
    idxbx_e[40] = 40;
    idxbx_e[41] = 41;
    idxbx_e[42] = 42;
    idxbx_e[43] = 43;
    idxbx_e[44] = 44;
    idxbx_e[45] = 45;
    idxbx_e[46] = 46;
    idxbx_e[47] = 47;
    idxbx_e[48] = 48;
    idxbx_e[49] = 49;
    idxbx_e[50] = 50;
    idxbx_e[51] = 51;
    idxbx_e[52] = 52;
    idxbx_e[53] = 53;
    idxbx_e[54] = 54;
    idxbx_e[55] = 55;
    idxbx_e[56] = 56;
    idxbx_e[57] = 57;
    idxbx_e[58] = 58;
    idxbx_e[59] = 59;
    idxbx_e[60] = 60;
    idxbx_e[61] = 61;
    idxbx_e[62] = 62;
    idxbx_e[63] = 63;
    idxbx_e[64] = 64;
    idxbx_e[65] = 65;
    idxbx_e[66] = 66;
    idxbx_e[67] = 67;
    idxbx_e[68] = 68;
    idxbx_e[69] = 69;
    idxbx_e[70] = 70;
    idxbx_e[71] = 71;
    idxbx_e[72] = 72;
    idxbx_e[73] = 73;
    idxbx_e[74] = 74;
    idxbx_e[75] = 75;
    idxbx_e[76] = 76;
    idxbx_e[77] = 77;
    idxbx_e[78] = 78;
    idxbx_e[79] = 79;
    idxbx_e[80] = 80;
    idxbx_e[81] = 81;
    idxbx_e[82] = 82;
    idxbx_e[83] = 83;
    idxbx_e[84] = 84;
    idxbx_e[85] = 85;
    idxbx_e[86] = 86;
    idxbx_e[87] = 87;
    idxbx_e[88] = 88;
    idxbx_e[89] = 89;
    idxbx_e[90] = 90;
    idxbx_e[91] = 91;
    idxbx_e[92] = 92;
    idxbx_e[93] = 93;
    idxbx_e[94] = 94;
    idxbx_e[95] = 95;
    idxbx_e[96] = 96;
    idxbx_e[97] = 97;
    idxbx_e[98] = 98;
    idxbx_e[99] = 99;
    idxbx_e[100] = 100;
    idxbx_e[101] = 101;
    idxbx_e[102] = 102;
    idxbx_e[103] = 103;
    idxbx_e[104] = 104;
    idxbx_e[105] = 105;
    idxbx_e[106] = 106;
    idxbx_e[107] = 107;
    idxbx_e[108] = 108;
    idxbx_e[109] = 109;
    idxbx_e[110] = 110;
    idxbx_e[111] = 111;
    idxbx_e[112] = 112;
    idxbx_e[113] = 113;
    idxbx_e[114] = 114;
    idxbx_e[115] = 115;
    idxbx_e[116] = 116;
    idxbx_e[117] = 117;
    idxbx_e[118] = 118;
    idxbx_e[119] = 119;
    idxbx_e[120] = 120;
    idxbx_e[121] = 121;
    idxbx_e[122] = 122;
    idxbx_e[123] = 123;
    idxbx_e[124] = 124;
    idxbx_e[125] = 125;
    idxbx_e[126] = 126;
    idxbx_e[127] = 127;
    idxbx_e[128] = 128;
    idxbx_e[129] = 129;
    idxbx_e[130] = 130;
    idxbx_e[131] = 131;
    idxbx_e[132] = 132;
    idxbx_e[133] = 133;
    idxbx_e[134] = 134;
    idxbx_e[135] = 135;
    idxbx_e[136] = 136;
    idxbx_e[137] = 137;
    idxbx_e[138] = 138;
    idxbx_e[139] = 139;
    idxbx_e[140] = 140;
    idxbx_e[141] = 141;
    idxbx_e[142] = 142;
    idxbx_e[143] = 143;
    idxbx_e[144] = 144;
    idxbx_e[145] = 145;
    idxbx_e[146] = 146;
    idxbx_e[147] = 147;
    idxbx_e[148] = 148;
    idxbx_e[149] = 149;
    idxbx_e[150] = 150;
    idxbx_e[151] = 151;
    idxbx_e[152] = 152;
    idxbx_e[153] = 153;
    idxbx_e[154] = 154;
    idxbx_e[155] = 155;
    idxbx_e[156] = 156;
    idxbx_e[157] = 157;
    idxbx_e[158] = 158;
    idxbx_e[159] = 159;
    idxbx_e[160] = 160;
    idxbx_e[161] = 161;
    idxbx_e[162] = 162;
    idxbx_e[163] = 163;
    idxbx_e[164] = 164;
    idxbx_e[165] = 165;
    idxbx_e[166] = 166;
    idxbx_e[167] = 167;
    idxbx_e[168] = 168;
    idxbx_e[169] = 169;
    idxbx_e[170] = 170;
    idxbx_e[171] = 171;
    idxbx_e[172] = 172;
    idxbx_e[173] = 173;
    idxbx_e[174] = 174;
    idxbx_e[175] = 175;
    idxbx_e[176] = 176;
    idxbx_e[177] = 177;
    idxbx_e[178] = 178;
    idxbx_e[179] = 179;
    idxbx_e[180] = 180;
    idxbx_e[181] = 181;
    idxbx_e[182] = 182;
    idxbx_e[183] = 183;
    idxbx_e[184] = 184;
    idxbx_e[185] = 185;
    idxbx_e[186] = 186;
    idxbx_e[187] = 187;
    idxbx_e[188] = 188;
    idxbx_e[189] = 189;
    idxbx_e[190] = 190;
    idxbx_e[191] = 191;
    idxbx_e[192] = 192;
    idxbx_e[193] = 193;
    idxbx_e[194] = 194;
    idxbx_e[195] = 195;
    idxbx_e[196] = 196;
    idxbx_e[197] = 197;
    idxbx_e[198] = 198;
    idxbx_e[199] = 199;
    idxbx_e[200] = 200;
    idxbx_e[201] = 201;
    idxbx_e[202] = 202;
    idxbx_e[203] = 203;
    idxbx_e[204] = 204;
    idxbx_e[205] = 205;
    idxbx_e[206] = 206;
    idxbx_e[207] = 207;
    idxbx_e[208] = 208;
    idxbx_e[209] = 209;
    idxbx_e[210] = 210;
    idxbx_e[211] = 211;
    idxbx_e[212] = 212;
    idxbx_e[213] = 213;
    idxbx_e[214] = 214;
    idxbx_e[215] = 215;
    idxbx_e[216] = 216;
    idxbx_e[217] = 217;
    idxbx_e[218] = 218;
    idxbx_e[219] = 219;
    idxbx_e[220] = 220;
    idxbx_e[221] = 221;
    idxbx_e[222] = 222;
    idxbx_e[223] = 223;
    idxbx_e[224] = 224;
    idxbx_e[225] = 225;
    idxbx_e[226] = 226;
    idxbx_e[227] = 227;
    idxbx_e[228] = 228;
    idxbx_e[229] = 229;
    idxbx_e[230] = 230;
    idxbx_e[231] = 231;
    idxbx_e[232] = 232;
    idxbx_e[233] = 233;
    idxbx_e[234] = 234;
    idxbx_e[235] = 235;
    idxbx_e[236] = 236;
    idxbx_e[237] = 237;
    idxbx_e[238] = 238;
    idxbx_e[239] = 239;
    double* lubx_e = calloc(2*NBXN, sizeof(double));
    double* lbx_e = lubx_e;
    double* ubx_e = lubx_e + NBXN;
    
    lbx_e[0] = -1;
    ubx_e[0] = 1;
    lbx_e[1] = -3;
    ubx_e[1] = 3;
    lbx_e[2] = -3;
    ubx_e[2] = 3;
    lbx_e[3] = -1;
    ubx_e[3] = 1;
    lbx_e[4] = -3;
    ubx_e[4] = 3;
    lbx_e[5] = -3;
    ubx_e[5] = 3;
    lbx_e[6] = -1;
    ubx_e[6] = 1;
    lbx_e[7] = -3;
    ubx_e[7] = 3;
    lbx_e[8] = -3;
    ubx_e[8] = 3;
    lbx_e[9] = -1;
    ubx_e[9] = 1;
    lbx_e[10] = -3;
    ubx_e[10] = 3;
    lbx_e[11] = -3;
    ubx_e[11] = 3;
    lbx_e[12] = -1;
    ubx_e[12] = 1;
    lbx_e[13] = -3;
    ubx_e[13] = 3;
    lbx_e[14] = -3;
    ubx_e[14] = 3;
    lbx_e[15] = -1;
    ubx_e[15] = 1;
    lbx_e[16] = -3;
    ubx_e[16] = 3;
    lbx_e[17] = -3;
    ubx_e[17] = 3;
    lbx_e[18] = -1;
    ubx_e[18] = 1;
    lbx_e[19] = -3;
    ubx_e[19] = 3;
    lbx_e[20] = -3;
    ubx_e[20] = 3;
    lbx_e[21] = -1;
    ubx_e[21] = 1;
    lbx_e[22] = -3;
    ubx_e[22] = 3;
    lbx_e[23] = -3;
    ubx_e[23] = 3;
    lbx_e[24] = -1;
    ubx_e[24] = 1;
    lbx_e[25] = -3;
    ubx_e[25] = 3;
    lbx_e[26] = -3;
    ubx_e[26] = 3;
    lbx_e[27] = -1;
    ubx_e[27] = 1;
    lbx_e[28] = -3;
    ubx_e[28] = 3;
    lbx_e[29] = -3;
    ubx_e[29] = 3;
    lbx_e[30] = -1;
    ubx_e[30] = 1;
    lbx_e[31] = -3;
    ubx_e[31] = 3;
    lbx_e[32] = -3;
    ubx_e[32] = 3;
    lbx_e[33] = -1;
    ubx_e[33] = 1;
    lbx_e[34] = -3;
    ubx_e[34] = 3;
    lbx_e[35] = -3;
    ubx_e[35] = 3;
    lbx_e[36] = -1;
    ubx_e[36] = 1;
    lbx_e[37] = -3;
    ubx_e[37] = 3;
    lbx_e[38] = -3;
    ubx_e[38] = 3;
    lbx_e[39] = -1;
    ubx_e[39] = 1;
    lbx_e[40] = -3;
    ubx_e[40] = 3;
    lbx_e[41] = -3;
    ubx_e[41] = 3;
    lbx_e[42] = -1;
    ubx_e[42] = 1;
    lbx_e[43] = -3;
    ubx_e[43] = 3;
    lbx_e[44] = -3;
    ubx_e[44] = 3;
    lbx_e[45] = -1;
    ubx_e[45] = 1;
    lbx_e[46] = -3;
    ubx_e[46] = 3;
    lbx_e[47] = -3;
    ubx_e[47] = 3;
    lbx_e[48] = -1;
    ubx_e[48] = 1;
    lbx_e[49] = -3;
    ubx_e[49] = 3;
    lbx_e[50] = -3;
    ubx_e[50] = 3;
    lbx_e[51] = -1;
    ubx_e[51] = 1;
    lbx_e[52] = -3;
    ubx_e[52] = 3;
    lbx_e[53] = -3;
    ubx_e[53] = 3;
    lbx_e[54] = -1;
    ubx_e[54] = 1;
    lbx_e[55] = -3;
    ubx_e[55] = 3;
    lbx_e[56] = -3;
    ubx_e[56] = 3;
    lbx_e[57] = -1;
    ubx_e[57] = 1;
    lbx_e[58] = -3;
    ubx_e[58] = 3;
    lbx_e[59] = -3;
    ubx_e[59] = 3;
    lbx_e[60] = -1;
    ubx_e[60] = 1;
    lbx_e[61] = -3;
    ubx_e[61] = 3;
    lbx_e[62] = -3;
    ubx_e[62] = 3;
    lbx_e[63] = -1;
    ubx_e[63] = 1;
    lbx_e[64] = -3;
    ubx_e[64] = 3;
    lbx_e[65] = -3;
    ubx_e[65] = 3;
    lbx_e[66] = -1;
    ubx_e[66] = 1;
    lbx_e[67] = -3;
    ubx_e[67] = 3;
    lbx_e[68] = -3;
    ubx_e[68] = 3;
    lbx_e[69] = -1;
    ubx_e[69] = 1;
    lbx_e[70] = -3;
    ubx_e[70] = 3;
    lbx_e[71] = -3;
    ubx_e[71] = 3;
    lbx_e[72] = -1;
    ubx_e[72] = 1;
    lbx_e[73] = -3;
    ubx_e[73] = 3;
    lbx_e[74] = -3;
    ubx_e[74] = 3;
    lbx_e[75] = -1;
    ubx_e[75] = 1;
    lbx_e[76] = -3;
    ubx_e[76] = 3;
    lbx_e[77] = -3;
    ubx_e[77] = 3;
    lbx_e[78] = -1;
    ubx_e[78] = 1;
    lbx_e[79] = -3;
    ubx_e[79] = 3;
    lbx_e[80] = -3;
    ubx_e[80] = 3;
    lbx_e[81] = -1;
    ubx_e[81] = 1;
    lbx_e[82] = -3;
    ubx_e[82] = 3;
    lbx_e[83] = -3;
    ubx_e[83] = 3;
    lbx_e[84] = -1;
    ubx_e[84] = 1;
    lbx_e[85] = -3;
    ubx_e[85] = 3;
    lbx_e[86] = -3;
    ubx_e[86] = 3;
    lbx_e[87] = -1;
    ubx_e[87] = 1;
    lbx_e[88] = -3;
    ubx_e[88] = 3;
    lbx_e[89] = -3;
    ubx_e[89] = 3;
    lbx_e[90] = -1;
    ubx_e[90] = 1;
    lbx_e[91] = -3;
    ubx_e[91] = 3;
    lbx_e[92] = -3;
    ubx_e[92] = 3;
    lbx_e[93] = -1;
    ubx_e[93] = 1;
    lbx_e[94] = -3;
    ubx_e[94] = 3;
    lbx_e[95] = -3;
    ubx_e[95] = 3;
    lbx_e[96] = -1;
    ubx_e[96] = 1;
    lbx_e[97] = -3;
    ubx_e[97] = 3;
    lbx_e[98] = -3;
    ubx_e[98] = 3;
    lbx_e[99] = -1;
    ubx_e[99] = 1;
    lbx_e[100] = -3;
    ubx_e[100] = 3;
    lbx_e[101] = -3;
    ubx_e[101] = 3;
    lbx_e[102] = -1;
    ubx_e[102] = 1;
    lbx_e[103] = -3;
    ubx_e[103] = 3;
    lbx_e[104] = -3;
    ubx_e[104] = 3;
    lbx_e[105] = -1;
    ubx_e[105] = 1;
    lbx_e[106] = -3;
    ubx_e[106] = 3;
    lbx_e[107] = -3;
    ubx_e[107] = 3;
    lbx_e[108] = -1;
    ubx_e[108] = 1;
    lbx_e[109] = -3;
    ubx_e[109] = 3;
    lbx_e[110] = -3;
    ubx_e[110] = 3;
    lbx_e[111] = -1;
    ubx_e[111] = 1;
    lbx_e[112] = -3;
    ubx_e[112] = 3;
    lbx_e[113] = -3;
    ubx_e[113] = 3;
    lbx_e[114] = -1;
    ubx_e[114] = 1;
    lbx_e[115] = -3;
    ubx_e[115] = 3;
    lbx_e[116] = -3;
    ubx_e[116] = 3;
    lbx_e[117] = -1;
    ubx_e[117] = 1;
    lbx_e[118] = -3;
    ubx_e[118] = 3;
    lbx_e[119] = -3;
    ubx_e[119] = 3;
    lbx_e[120] = -1;
    ubx_e[120] = 1;
    lbx_e[121] = -3;
    ubx_e[121] = 3;
    lbx_e[122] = -3;
    ubx_e[122] = 3;
    lbx_e[123] = -1;
    ubx_e[123] = 1;
    lbx_e[124] = -3;
    ubx_e[124] = 3;
    lbx_e[125] = -3;
    ubx_e[125] = 3;
    lbx_e[126] = -1;
    ubx_e[126] = 1;
    lbx_e[127] = -3;
    ubx_e[127] = 3;
    lbx_e[128] = -3;
    ubx_e[128] = 3;
    lbx_e[129] = -1;
    ubx_e[129] = 1;
    lbx_e[130] = -3;
    ubx_e[130] = 3;
    lbx_e[131] = -3;
    ubx_e[131] = 3;
    lbx_e[132] = -1;
    ubx_e[132] = 1;
    lbx_e[133] = -3;
    ubx_e[133] = 3;
    lbx_e[134] = -3;
    ubx_e[134] = 3;
    lbx_e[135] = -1;
    ubx_e[135] = 1;
    lbx_e[136] = -3;
    ubx_e[136] = 3;
    lbx_e[137] = -3;
    ubx_e[137] = 3;
    lbx_e[138] = -1;
    ubx_e[138] = 1;
    lbx_e[139] = -3;
    ubx_e[139] = 3;
    lbx_e[140] = -3;
    ubx_e[140] = 3;
    lbx_e[141] = -1;
    ubx_e[141] = 1;
    lbx_e[142] = -3;
    ubx_e[142] = 3;
    lbx_e[143] = -3;
    ubx_e[143] = 3;
    lbx_e[144] = -1;
    ubx_e[144] = 1;
    lbx_e[145] = -3;
    ubx_e[145] = 3;
    lbx_e[146] = -3;
    ubx_e[146] = 3;
    lbx_e[147] = -1;
    ubx_e[147] = 1;
    lbx_e[148] = -3;
    ubx_e[148] = 3;
    lbx_e[149] = -3;
    ubx_e[149] = 3;
    lbx_e[150] = -1;
    ubx_e[150] = 1;
    lbx_e[151] = -3;
    ubx_e[151] = 3;
    lbx_e[152] = -3;
    ubx_e[152] = 3;
    lbx_e[153] = -1;
    ubx_e[153] = 1;
    lbx_e[154] = -3;
    ubx_e[154] = 3;
    lbx_e[155] = -3;
    ubx_e[155] = 3;
    lbx_e[156] = -1;
    ubx_e[156] = 1;
    lbx_e[157] = -3;
    ubx_e[157] = 3;
    lbx_e[158] = -3;
    ubx_e[158] = 3;
    lbx_e[159] = -1;
    ubx_e[159] = 1;
    lbx_e[160] = -3;
    ubx_e[160] = 3;
    lbx_e[161] = -3;
    ubx_e[161] = 3;
    lbx_e[162] = -1;
    ubx_e[162] = 1;
    lbx_e[163] = -3;
    ubx_e[163] = 3;
    lbx_e[164] = -3;
    ubx_e[164] = 3;
    lbx_e[165] = -1;
    ubx_e[165] = 1;
    lbx_e[166] = -3;
    ubx_e[166] = 3;
    lbx_e[167] = -3;
    ubx_e[167] = 3;
    lbx_e[168] = -1;
    ubx_e[168] = 1;
    lbx_e[169] = -3;
    ubx_e[169] = 3;
    lbx_e[170] = -3;
    ubx_e[170] = 3;
    lbx_e[171] = -1;
    ubx_e[171] = 1;
    lbx_e[172] = -3;
    ubx_e[172] = 3;
    lbx_e[173] = -3;
    ubx_e[173] = 3;
    lbx_e[174] = -1;
    ubx_e[174] = 1;
    lbx_e[175] = -3;
    ubx_e[175] = 3;
    lbx_e[176] = -3;
    ubx_e[176] = 3;
    lbx_e[177] = -1;
    ubx_e[177] = 1;
    lbx_e[178] = -3;
    ubx_e[178] = 3;
    lbx_e[179] = -3;
    ubx_e[179] = 3;
    lbx_e[180] = -1;
    ubx_e[180] = 1;
    lbx_e[181] = -3;
    ubx_e[181] = 3;
    lbx_e[182] = -3;
    ubx_e[182] = 3;
    lbx_e[183] = -1;
    ubx_e[183] = 1;
    lbx_e[184] = -3;
    ubx_e[184] = 3;
    lbx_e[185] = -3;
    ubx_e[185] = 3;
    lbx_e[186] = -1;
    ubx_e[186] = 1;
    lbx_e[187] = -3;
    ubx_e[187] = 3;
    lbx_e[188] = -3;
    ubx_e[188] = 3;
    lbx_e[189] = -1;
    ubx_e[189] = 1;
    lbx_e[190] = -3;
    ubx_e[190] = 3;
    lbx_e[191] = -3;
    ubx_e[191] = 3;
    lbx_e[192] = -1;
    ubx_e[192] = 1;
    lbx_e[193] = -3;
    ubx_e[193] = 3;
    lbx_e[194] = -3;
    ubx_e[194] = 3;
    lbx_e[195] = -1;
    ubx_e[195] = 1;
    lbx_e[196] = -3;
    ubx_e[196] = 3;
    lbx_e[197] = -3;
    ubx_e[197] = 3;
    lbx_e[198] = -1;
    ubx_e[198] = 1;
    lbx_e[199] = -3;
    ubx_e[199] = 3;
    lbx_e[200] = -3;
    ubx_e[200] = 3;
    lbx_e[201] = -1;
    ubx_e[201] = 1;
    lbx_e[202] = -3;
    ubx_e[202] = 3;
    lbx_e[203] = -3;
    ubx_e[203] = 3;
    lbx_e[204] = -1;
    ubx_e[204] = 1;
    lbx_e[205] = -3;
    ubx_e[205] = 3;
    lbx_e[206] = -3;
    ubx_e[206] = 3;
    lbx_e[207] = -1;
    ubx_e[207] = 1;
    lbx_e[208] = -3;
    ubx_e[208] = 3;
    lbx_e[209] = -3;
    ubx_e[209] = 3;
    lbx_e[210] = -1;
    ubx_e[210] = 1;
    lbx_e[211] = -3;
    ubx_e[211] = 3;
    lbx_e[212] = -3;
    ubx_e[212] = 3;
    lbx_e[213] = -1;
    ubx_e[213] = 1;
    lbx_e[214] = -3;
    ubx_e[214] = 3;
    lbx_e[215] = -3;
    ubx_e[215] = 3;
    lbx_e[216] = -1;
    ubx_e[216] = 1;
    lbx_e[217] = -3;
    ubx_e[217] = 3;
    lbx_e[218] = -3;
    ubx_e[218] = 3;
    lbx_e[219] = -1;
    ubx_e[219] = 1;
    lbx_e[220] = -3;
    ubx_e[220] = 3;
    lbx_e[221] = -3;
    ubx_e[221] = 3;
    lbx_e[222] = -1;
    ubx_e[222] = 1;
    lbx_e[223] = -3;
    ubx_e[223] = 3;
    lbx_e[224] = -3;
    ubx_e[224] = 3;
    lbx_e[225] = -1;
    ubx_e[225] = 1;
    lbx_e[226] = -3;
    ubx_e[226] = 3;
    lbx_e[227] = -3;
    ubx_e[227] = 3;
    lbx_e[228] = -1;
    ubx_e[228] = 1;
    lbx_e[229] = -3;
    ubx_e[229] = 3;
    lbx_e[230] = -3;
    ubx_e[230] = 3;
    lbx_e[231] = -1;
    ubx_e[231] = 1;
    lbx_e[232] = -3;
    ubx_e[232] = 3;
    lbx_e[233] = -3;
    ubx_e[233] = 3;
    lbx_e[234] = -1;
    ubx_e[234] = 1;
    lbx_e[235] = -3;
    ubx_e[235] = 3;
    lbx_e[236] = -3;
    ubx_e[236] = 3;
    lbx_e[237] = -1;
    ubx_e[237] = 1;
    lbx_e[238] = -3;
    ubx_e[238] = 3;
    lbx_e[239] = -3;
    ubx_e[239] = 3;
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "idxbx", idxbx_e);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "lbx", lbx_e);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "ubx", ubx_e);
    free(idxbx_e);
    free(lubx_e);












    // set up nonlinear constraints for last stage
    double* luh_e = calloc(2*NHN, sizeof(double));
    double* lh_e = luh_e;
    double* uh_e = luh_e + NHN;
    
    lh_e[0] = -1;
    lh_e[1] = -3;
    lh_e[2] = -3;
    lh_e[3] = -1;
    lh_e[4] = -3;
    lh_e[5] = -3;
    lh_e[6] = -1;
    lh_e[7] = -3;
    lh_e[8] = -3;
    lh_e[9] = -1;
    lh_e[10] = -3;
    lh_e[11] = -3;
    lh_e[12] = -1;
    lh_e[13] = -3;
    lh_e[14] = -3;
    lh_e[15] = -1;
    lh_e[16] = -3;
    lh_e[17] = -3;
    lh_e[18] = -1;
    lh_e[19] = -3;
    lh_e[20] = -3;
    lh_e[21] = -1;
    lh_e[22] = -3;
    lh_e[23] = -3;
    lh_e[24] = -1;
    lh_e[25] = -3;
    lh_e[26] = -3;
    lh_e[27] = -1;
    lh_e[28] = -3;
    lh_e[29] = -3;
    lh_e[30] = -1;
    lh_e[31] = -3;
    lh_e[32] = -3;
    lh_e[33] = -1;
    lh_e[34] = -3;
    lh_e[35] = -3;
    lh_e[36] = -1;
    lh_e[37] = -3;
    lh_e[38] = -3;
    lh_e[39] = -1;
    lh_e[40] = -3;
    lh_e[41] = -3;
    lh_e[42] = -1;
    lh_e[43] = -3;
    lh_e[44] = -3;
    lh_e[45] = -1;
    lh_e[46] = -3;
    lh_e[47] = -3;
    lh_e[48] = -1;
    lh_e[49] = -3;
    lh_e[50] = -3;
    lh_e[51] = -1;
    lh_e[52] = -3;
    lh_e[53] = -3;
    lh_e[54] = -1;
    lh_e[55] = -3;
    lh_e[56] = -3;
    lh_e[57] = -1;
    lh_e[58] = -3;
    lh_e[59] = -3;
    lh_e[60] = -1;
    lh_e[61] = -3;
    lh_e[62] = -3;
    lh_e[63] = -1;
    lh_e[64] = -3;
    lh_e[65] = -3;
    lh_e[66] = -1;
    lh_e[67] = -3;
    lh_e[68] = -3;
    lh_e[69] = -1;
    lh_e[70] = -3;
    lh_e[71] = -3;
    lh_e[72] = -1;
    lh_e[73] = -3;
    lh_e[74] = -3;
    lh_e[75] = -1;
    lh_e[76] = -3;
    lh_e[77] = -3;
    lh_e[78] = -1;
    lh_e[79] = -3;
    lh_e[80] = -3;
    lh_e[81] = -1;
    lh_e[82] = -3;
    lh_e[83] = -3;
    lh_e[84] = -1;
    lh_e[85] = -3;
    lh_e[86] = -3;
    lh_e[87] = -1;
    lh_e[88] = -3;
    lh_e[89] = -3;
    lh_e[90] = -1;
    lh_e[91] = -3;
    lh_e[92] = -3;
    lh_e[93] = -1;
    lh_e[94] = -3;
    lh_e[95] = -3;
    lh_e[96] = -1;
    lh_e[97] = -3;
    lh_e[98] = -3;
    lh_e[99] = -1;
    lh_e[100] = -3;
    lh_e[101] = -3;
    lh_e[102] = -1;
    lh_e[103] = -3;
    lh_e[104] = -3;
    lh_e[105] = -1;
    lh_e[106] = -3;
    lh_e[107] = -3;
    lh_e[108] = -1;
    lh_e[109] = -3;
    lh_e[110] = -3;
    lh_e[111] = -1;
    lh_e[112] = -3;
    lh_e[113] = -3;
    lh_e[114] = -1;
    lh_e[115] = -3;
    lh_e[116] = -3;
    lh_e[117] = -1;
    lh_e[118] = -3;
    lh_e[119] = -3;
    lh_e[120] = -1;
    lh_e[121] = -3;
    lh_e[122] = -3;
    lh_e[123] = -1;
    lh_e[124] = -3;
    lh_e[125] = -3;
    lh_e[126] = -1;
    lh_e[127] = -3;
    lh_e[128] = -3;
    lh_e[129] = -1;
    lh_e[130] = -3;
    lh_e[131] = -3;
    lh_e[132] = -1;
    lh_e[133] = -3;
    lh_e[134] = -3;
    lh_e[135] = -1;
    lh_e[136] = -3;
    lh_e[137] = -3;
    lh_e[138] = -1;
    lh_e[139] = -3;
    lh_e[140] = -3;
    lh_e[141] = -1;
    lh_e[142] = -3;
    lh_e[143] = -3;
    lh_e[144] = -1;
    lh_e[145] = -3;
    lh_e[146] = -3;
    lh_e[147] = -1;
    lh_e[148] = -3;
    lh_e[149] = -3;
    lh_e[150] = -1;
    lh_e[151] = -3;
    lh_e[152] = -3;
    lh_e[153] = -1;
    lh_e[154] = -3;
    lh_e[155] = -3;
    lh_e[156] = -1;
    lh_e[157] = -3;
    lh_e[158] = -3;
    lh_e[159] = -1;
    lh_e[160] = -3;
    lh_e[161] = -3;
    lh_e[162] = -1;
    lh_e[163] = -3;
    lh_e[164] = -3;
    lh_e[165] = -1;
    lh_e[166] = -3;
    lh_e[167] = -3;
    lh_e[168] = -1;
    lh_e[169] = -3;
    lh_e[170] = -3;
    lh_e[171] = -1;
    lh_e[172] = -3;
    lh_e[173] = -3;
    lh_e[174] = -1;
    lh_e[175] = -3;
    lh_e[176] = -3;
    lh_e[177] = -1;
    lh_e[178] = -3;
    lh_e[179] = -3;
    lh_e[180] = -1;
    lh_e[181] = -3;
    lh_e[182] = -3;
    lh_e[183] = -1;
    lh_e[184] = -3;
    lh_e[185] = -3;
    lh_e[186] = -1;
    lh_e[187] = -3;
    lh_e[188] = -3;
    lh_e[189] = -1;
    lh_e[190] = -3;
    lh_e[191] = -3;
    lh_e[192] = -1;
    lh_e[193] = -3;
    lh_e[194] = -3;
    lh_e[195] = -1;
    lh_e[196] = -3;
    lh_e[197] = -3;
    lh_e[198] = -1;
    lh_e[199] = -3;
    lh_e[200] = -3;
    lh_e[201] = -1;
    lh_e[202] = -3;
    lh_e[203] = -3;
    lh_e[204] = -1;
    lh_e[205] = -3;
    lh_e[206] = -3;
    lh_e[207] = -1;
    lh_e[208] = -3;
    lh_e[209] = -3;
    lh_e[210] = -1;
    lh_e[211] = -3;
    lh_e[212] = -3;
    lh_e[213] = -1;
    lh_e[214] = -3;
    lh_e[215] = -3;
    lh_e[216] = -1;
    lh_e[217] = -3;
    lh_e[218] = -3;
    lh_e[219] = -1;
    lh_e[220] = -3;
    lh_e[221] = -3;
    lh_e[222] = -1;
    lh_e[223] = -3;
    lh_e[224] = -3;
    lh_e[225] = -1;
    lh_e[226] = -3;
    lh_e[227] = -3;
    lh_e[228] = -1;
    lh_e[229] = -3;
    lh_e[230] = -3;
    lh_e[231] = -1;
    lh_e[232] = -3;
    lh_e[233] = -3;
    lh_e[234] = -1;
    lh_e[235] = -3;
    lh_e[236] = -3;
    lh_e[237] = -1;
    lh_e[238] = -3;
    lh_e[239] = -3;
    lh_e[240] = -1;
    lh_e[241] = -3;
    lh_e[242] = -3;
    lh_e[243] = -1;
    lh_e[244] = -3;
    lh_e[245] = -3;
    lh_e[246] = -1;
    lh_e[247] = -3;
    lh_e[248] = -3;
    lh_e[249] = -1;
    lh_e[250] = -3;
    lh_e[251] = -3;
    lh_e[252] = -1;
    lh_e[253] = -3;
    lh_e[254] = -3;
    lh_e[255] = -1;
    lh_e[256] = -3;
    lh_e[257] = -3;
    lh_e[258] = -1;
    lh_e[259] = -3;
    lh_e[260] = -3;
    lh_e[261] = -1;
    lh_e[262] = -3;
    lh_e[263] = -3;
    lh_e[264] = -1;
    lh_e[265] = -3;
    lh_e[266] = -3;
    lh_e[267] = -1;
    lh_e[268] = -3;
    lh_e[269] = -3;
    lh_e[270] = -1;
    lh_e[271] = -3;
    lh_e[272] = -3;
    lh_e[273] = -1;
    lh_e[274] = -3;
    lh_e[275] = -3;
    lh_e[276] = -1;
    lh_e[277] = -3;
    lh_e[278] = -3;
    lh_e[279] = -1;
    lh_e[280] = -3;
    lh_e[281] = -3;
    lh_e[282] = -1;
    lh_e[283] = -3;
    lh_e[284] = -3;
    lh_e[285] = -1;
    lh_e[286] = -3;
    lh_e[287] = -3;
    lh_e[288] = -1;
    lh_e[289] = -3;
    lh_e[290] = -3;
    lh_e[291] = -1;
    lh_e[292] = -3;
    lh_e[293] = -3;
    lh_e[294] = -1;
    lh_e[295] = -3;
    lh_e[296] = -3;
    lh_e[297] = -1;
    lh_e[298] = -3;
    lh_e[299] = -3;
    lh_e[300] = -1;
    lh_e[301] = -3;
    lh_e[302] = -3;
    lh_e[303] = -1;
    lh_e[304] = -3;
    lh_e[305] = -3;
    lh_e[306] = -1;
    lh_e[307] = -3;
    lh_e[308] = -3;
    lh_e[309] = -1;
    lh_e[310] = -3;
    lh_e[311] = -3;
    lh_e[312] = -1;
    lh_e[313] = -3;
    lh_e[314] = -3;
    lh_e[315] = -1;
    lh_e[316] = -3;
    lh_e[317] = -3;
    lh_e[318] = -1;
    lh_e[319] = -3;
    lh_e[320] = -3;
    lh_e[321] = -1;
    lh_e[322] = -3;
    lh_e[323] = -3;
    lh_e[324] = -1;
    lh_e[325] = -3;
    lh_e[326] = -3;
    lh_e[327] = -1;
    lh_e[328] = -3;
    lh_e[329] = -3;
    lh_e[330] = -1;
    lh_e[331] = -3;
    lh_e[332] = -3;
    lh_e[333] = -1;
    lh_e[334] = -3;
    lh_e[335] = -3;
    lh_e[336] = -1;
    lh_e[337] = -3;
    lh_e[338] = -3;
    lh_e[339] = -1;
    lh_e[340] = -3;
    lh_e[341] = -3;
    lh_e[342] = -1;
    lh_e[343] = -3;
    lh_e[344] = -3;
    lh_e[345] = -1;
    lh_e[346] = -3;
    lh_e[347] = -3;
    lh_e[348] = -1;
    lh_e[349] = -3;
    lh_e[350] = -3;
    lh_e[351] = -1;
    lh_e[352] = -3;
    lh_e[353] = -3;
    lh_e[354] = -1;
    lh_e[355] = -3;
    lh_e[356] = -3;
    lh_e[357] = -1;
    lh_e[358] = -3;
    lh_e[359] = -3;
    lh_e[360] = -1;
    lh_e[361] = -3;
    lh_e[362] = -3;
    lh_e[363] = -1;
    lh_e[364] = -3;
    lh_e[365] = -3;
    lh_e[366] = -1;
    lh_e[367] = -3;
    lh_e[368] = -3;
    lh_e[369] = -1;
    lh_e[370] = -3;
    lh_e[371] = -3;
    lh_e[372] = -1;
    lh_e[373] = -3;
    lh_e[374] = -3;
    lh_e[375] = -1;
    lh_e[376] = -3;
    lh_e[377] = -3;
    lh_e[378] = -1;
    lh_e[379] = -3;
    lh_e[380] = -3;
    lh_e[381] = -1;
    lh_e[382] = -3;
    lh_e[383] = -3;
    lh_e[384] = -1;
    lh_e[385] = -3;
    lh_e[386] = -3;
    lh_e[387] = -1;
    lh_e[388] = -3;
    lh_e[389] = -3;
    lh_e[390] = -1;
    lh_e[391] = -3;
    lh_e[392] = -3;
    lh_e[393] = -1;
    lh_e[394] = -3;
    lh_e[395] = -3;
    lh_e[396] = -1;
    lh_e[397] = -3;
    lh_e[398] = -3;
    lh_e[399] = -1;
    lh_e[400] = -3;
    lh_e[401] = -3;
    lh_e[402] = -1;
    lh_e[403] = -3;
    lh_e[404] = -3;
    lh_e[405] = -1;
    lh_e[406] = -3;
    lh_e[407] = -3;
    lh_e[408] = -1;
    lh_e[409] = -3;
    lh_e[410] = -3;
    lh_e[411] = -1;
    lh_e[412] = -3;
    lh_e[413] = -3;
    lh_e[414] = -1;
    lh_e[415] = -3;
    lh_e[416] = -3;
    lh_e[417] = -1;
    lh_e[418] = -3;
    lh_e[419] = -3;
    lh_e[420] = -1;
    lh_e[421] = -3;
    lh_e[422] = -3;
    lh_e[423] = -1;
    lh_e[424] = -3;
    lh_e[425] = -3;
    lh_e[426] = -1;
    lh_e[427] = -3;
    lh_e[428] = -3;
    lh_e[429] = -1;
    lh_e[430] = -3;
    lh_e[431] = -3;
    lh_e[432] = -1;
    lh_e[433] = -3;
    lh_e[434] = -3;
    lh_e[435] = -1;
    lh_e[436] = -3;
    lh_e[437] = -3;
    lh_e[438] = -1;
    lh_e[439] = -3;
    lh_e[440] = -3;
    lh_e[441] = -1;
    lh_e[442] = -3;
    lh_e[443] = -3;
    lh_e[444] = -1;
    lh_e[445] = -3;
    lh_e[446] = -3;
    lh_e[447] = -1;
    lh_e[448] = -3;
    lh_e[449] = -3;
    lh_e[450] = -1;
    lh_e[451] = -3;
    lh_e[452] = -3;
    lh_e[453] = -1;
    lh_e[454] = -3;
    lh_e[455] = -3;
    lh_e[456] = -1;
    lh_e[457] = -3;
    lh_e[458] = -3;
    lh_e[459] = -1;
    lh_e[460] = -3;
    lh_e[461] = -3;
    lh_e[462] = -1;
    lh_e[463] = -3;
    lh_e[464] = -3;
    lh_e[465] = -1;
    lh_e[466] = -3;
    lh_e[467] = -3;
    lh_e[468] = -1;
    lh_e[469] = -3;
    lh_e[470] = -3;
    lh_e[471] = -1;
    lh_e[472] = -3;
    lh_e[473] = -3;
    lh_e[474] = -1;
    lh_e[475] = -3;
    lh_e[476] = -3;
    lh_e[477] = -1;
    lh_e[478] = -3;
    lh_e[479] = -3;

    
    uh_e[0] = 1;
    uh_e[1] = 3;
    uh_e[2] = 3;
    uh_e[3] = 1;
    uh_e[4] = 3;
    uh_e[5] = 3;
    uh_e[6] = 1;
    uh_e[7] = 3;
    uh_e[8] = 3;
    uh_e[9] = 1;
    uh_e[10] = 3;
    uh_e[11] = 3;
    uh_e[12] = 1;
    uh_e[13] = 3;
    uh_e[14] = 3;
    uh_e[15] = 1;
    uh_e[16] = 3;
    uh_e[17] = 3;
    uh_e[18] = 1;
    uh_e[19] = 3;
    uh_e[20] = 3;
    uh_e[21] = 1;
    uh_e[22] = 3;
    uh_e[23] = 3;
    uh_e[24] = 1;
    uh_e[25] = 3;
    uh_e[26] = 3;
    uh_e[27] = 1;
    uh_e[28] = 3;
    uh_e[29] = 3;
    uh_e[30] = 1;
    uh_e[31] = 3;
    uh_e[32] = 3;
    uh_e[33] = 1;
    uh_e[34] = 3;
    uh_e[35] = 3;
    uh_e[36] = 1;
    uh_e[37] = 3;
    uh_e[38] = 3;
    uh_e[39] = 1;
    uh_e[40] = 3;
    uh_e[41] = 3;
    uh_e[42] = 1;
    uh_e[43] = 3;
    uh_e[44] = 3;
    uh_e[45] = 1;
    uh_e[46] = 3;
    uh_e[47] = 3;
    uh_e[48] = 1;
    uh_e[49] = 3;
    uh_e[50] = 3;
    uh_e[51] = 1;
    uh_e[52] = 3;
    uh_e[53] = 3;
    uh_e[54] = 1;
    uh_e[55] = 3;
    uh_e[56] = 3;
    uh_e[57] = 1;
    uh_e[58] = 3;
    uh_e[59] = 3;
    uh_e[60] = 1;
    uh_e[61] = 3;
    uh_e[62] = 3;
    uh_e[63] = 1;
    uh_e[64] = 3;
    uh_e[65] = 3;
    uh_e[66] = 1;
    uh_e[67] = 3;
    uh_e[68] = 3;
    uh_e[69] = 1;
    uh_e[70] = 3;
    uh_e[71] = 3;
    uh_e[72] = 1;
    uh_e[73] = 3;
    uh_e[74] = 3;
    uh_e[75] = 1;
    uh_e[76] = 3;
    uh_e[77] = 3;
    uh_e[78] = 1;
    uh_e[79] = 3;
    uh_e[80] = 3;
    uh_e[81] = 1;
    uh_e[82] = 3;
    uh_e[83] = 3;
    uh_e[84] = 1;
    uh_e[85] = 3;
    uh_e[86] = 3;
    uh_e[87] = 1;
    uh_e[88] = 3;
    uh_e[89] = 3;
    uh_e[90] = 1;
    uh_e[91] = 3;
    uh_e[92] = 3;
    uh_e[93] = 1;
    uh_e[94] = 3;
    uh_e[95] = 3;
    uh_e[96] = 1;
    uh_e[97] = 3;
    uh_e[98] = 3;
    uh_e[99] = 1;
    uh_e[100] = 3;
    uh_e[101] = 3;
    uh_e[102] = 1;
    uh_e[103] = 3;
    uh_e[104] = 3;
    uh_e[105] = 1;
    uh_e[106] = 3;
    uh_e[107] = 3;
    uh_e[108] = 1;
    uh_e[109] = 3;
    uh_e[110] = 3;
    uh_e[111] = 1;
    uh_e[112] = 3;
    uh_e[113] = 3;
    uh_e[114] = 1;
    uh_e[115] = 3;
    uh_e[116] = 3;
    uh_e[117] = 1;
    uh_e[118] = 3;
    uh_e[119] = 3;
    uh_e[120] = 1;
    uh_e[121] = 3;
    uh_e[122] = 3;
    uh_e[123] = 1;
    uh_e[124] = 3;
    uh_e[125] = 3;
    uh_e[126] = 1;
    uh_e[127] = 3;
    uh_e[128] = 3;
    uh_e[129] = 1;
    uh_e[130] = 3;
    uh_e[131] = 3;
    uh_e[132] = 1;
    uh_e[133] = 3;
    uh_e[134] = 3;
    uh_e[135] = 1;
    uh_e[136] = 3;
    uh_e[137] = 3;
    uh_e[138] = 1;
    uh_e[139] = 3;
    uh_e[140] = 3;
    uh_e[141] = 1;
    uh_e[142] = 3;
    uh_e[143] = 3;
    uh_e[144] = 1;
    uh_e[145] = 3;
    uh_e[146] = 3;
    uh_e[147] = 1;
    uh_e[148] = 3;
    uh_e[149] = 3;
    uh_e[150] = 1;
    uh_e[151] = 3;
    uh_e[152] = 3;
    uh_e[153] = 1;
    uh_e[154] = 3;
    uh_e[155] = 3;
    uh_e[156] = 1;
    uh_e[157] = 3;
    uh_e[158] = 3;
    uh_e[159] = 1;
    uh_e[160] = 3;
    uh_e[161] = 3;
    uh_e[162] = 1;
    uh_e[163] = 3;
    uh_e[164] = 3;
    uh_e[165] = 1;
    uh_e[166] = 3;
    uh_e[167] = 3;
    uh_e[168] = 1;
    uh_e[169] = 3;
    uh_e[170] = 3;
    uh_e[171] = 1;
    uh_e[172] = 3;
    uh_e[173] = 3;
    uh_e[174] = 1;
    uh_e[175] = 3;
    uh_e[176] = 3;
    uh_e[177] = 1;
    uh_e[178] = 3;
    uh_e[179] = 3;
    uh_e[180] = 1;
    uh_e[181] = 3;
    uh_e[182] = 3;
    uh_e[183] = 1;
    uh_e[184] = 3;
    uh_e[185] = 3;
    uh_e[186] = 1;
    uh_e[187] = 3;
    uh_e[188] = 3;
    uh_e[189] = 1;
    uh_e[190] = 3;
    uh_e[191] = 3;
    uh_e[192] = 1;
    uh_e[193] = 3;
    uh_e[194] = 3;
    uh_e[195] = 1;
    uh_e[196] = 3;
    uh_e[197] = 3;
    uh_e[198] = 1;
    uh_e[199] = 3;
    uh_e[200] = 3;
    uh_e[201] = 1;
    uh_e[202] = 3;
    uh_e[203] = 3;
    uh_e[204] = 1;
    uh_e[205] = 3;
    uh_e[206] = 3;
    uh_e[207] = 1;
    uh_e[208] = 3;
    uh_e[209] = 3;
    uh_e[210] = 1;
    uh_e[211] = 3;
    uh_e[212] = 3;
    uh_e[213] = 1;
    uh_e[214] = 3;
    uh_e[215] = 3;
    uh_e[216] = 1;
    uh_e[217] = 3;
    uh_e[218] = 3;
    uh_e[219] = 1;
    uh_e[220] = 3;
    uh_e[221] = 3;
    uh_e[222] = 1;
    uh_e[223] = 3;
    uh_e[224] = 3;
    uh_e[225] = 1;
    uh_e[226] = 3;
    uh_e[227] = 3;
    uh_e[228] = 1;
    uh_e[229] = 3;
    uh_e[230] = 3;
    uh_e[231] = 1;
    uh_e[232] = 3;
    uh_e[233] = 3;
    uh_e[234] = 1;
    uh_e[235] = 3;
    uh_e[236] = 3;
    uh_e[237] = 1;
    uh_e[238] = 3;
    uh_e[239] = 3;
    uh_e[240] = 1;
    uh_e[241] = 3;
    uh_e[242] = 3;
    uh_e[243] = 1;
    uh_e[244] = 3;
    uh_e[245] = 3;
    uh_e[246] = 1;
    uh_e[247] = 3;
    uh_e[248] = 3;
    uh_e[249] = 1;
    uh_e[250] = 3;
    uh_e[251] = 3;
    uh_e[252] = 1;
    uh_e[253] = 3;
    uh_e[254] = 3;
    uh_e[255] = 1;
    uh_e[256] = 3;
    uh_e[257] = 3;
    uh_e[258] = 1;
    uh_e[259] = 3;
    uh_e[260] = 3;
    uh_e[261] = 1;
    uh_e[262] = 3;
    uh_e[263] = 3;
    uh_e[264] = 1;
    uh_e[265] = 3;
    uh_e[266] = 3;
    uh_e[267] = 1;
    uh_e[268] = 3;
    uh_e[269] = 3;
    uh_e[270] = 1;
    uh_e[271] = 3;
    uh_e[272] = 3;
    uh_e[273] = 1;
    uh_e[274] = 3;
    uh_e[275] = 3;
    uh_e[276] = 1;
    uh_e[277] = 3;
    uh_e[278] = 3;
    uh_e[279] = 1;
    uh_e[280] = 3;
    uh_e[281] = 3;
    uh_e[282] = 1;
    uh_e[283] = 3;
    uh_e[284] = 3;
    uh_e[285] = 1;
    uh_e[286] = 3;
    uh_e[287] = 3;
    uh_e[288] = 1;
    uh_e[289] = 3;
    uh_e[290] = 3;
    uh_e[291] = 1;
    uh_e[292] = 3;
    uh_e[293] = 3;
    uh_e[294] = 1;
    uh_e[295] = 3;
    uh_e[296] = 3;
    uh_e[297] = 1;
    uh_e[298] = 3;
    uh_e[299] = 3;
    uh_e[300] = 1;
    uh_e[301] = 3;
    uh_e[302] = 3;
    uh_e[303] = 1;
    uh_e[304] = 3;
    uh_e[305] = 3;
    uh_e[306] = 1;
    uh_e[307] = 3;
    uh_e[308] = 3;
    uh_e[309] = 1;
    uh_e[310] = 3;
    uh_e[311] = 3;
    uh_e[312] = 1;
    uh_e[313] = 3;
    uh_e[314] = 3;
    uh_e[315] = 1;
    uh_e[316] = 3;
    uh_e[317] = 3;
    uh_e[318] = 1;
    uh_e[319] = 3;
    uh_e[320] = 3;
    uh_e[321] = 1;
    uh_e[322] = 3;
    uh_e[323] = 3;
    uh_e[324] = 1;
    uh_e[325] = 3;
    uh_e[326] = 3;
    uh_e[327] = 1;
    uh_e[328] = 3;
    uh_e[329] = 3;
    uh_e[330] = 1;
    uh_e[331] = 3;
    uh_e[332] = 3;
    uh_e[333] = 1;
    uh_e[334] = 3;
    uh_e[335] = 3;
    uh_e[336] = 1;
    uh_e[337] = 3;
    uh_e[338] = 3;
    uh_e[339] = 1;
    uh_e[340] = 3;
    uh_e[341] = 3;
    uh_e[342] = 1;
    uh_e[343] = 3;
    uh_e[344] = 3;
    uh_e[345] = 1;
    uh_e[346] = 3;
    uh_e[347] = 3;
    uh_e[348] = 1;
    uh_e[349] = 3;
    uh_e[350] = 3;
    uh_e[351] = 1;
    uh_e[352] = 3;
    uh_e[353] = 3;
    uh_e[354] = 1;
    uh_e[355] = 3;
    uh_e[356] = 3;
    uh_e[357] = 1;
    uh_e[358] = 3;
    uh_e[359] = 3;
    uh_e[360] = 1;
    uh_e[361] = 3;
    uh_e[362] = 3;
    uh_e[363] = 1;
    uh_e[364] = 3;
    uh_e[365] = 3;
    uh_e[366] = 1;
    uh_e[367] = 3;
    uh_e[368] = 3;
    uh_e[369] = 1;
    uh_e[370] = 3;
    uh_e[371] = 3;
    uh_e[372] = 1;
    uh_e[373] = 3;
    uh_e[374] = 3;
    uh_e[375] = 1;
    uh_e[376] = 3;
    uh_e[377] = 3;
    uh_e[378] = 1;
    uh_e[379] = 3;
    uh_e[380] = 3;
    uh_e[381] = 1;
    uh_e[382] = 3;
    uh_e[383] = 3;
    uh_e[384] = 1;
    uh_e[385] = 3;
    uh_e[386] = 3;
    uh_e[387] = 1;
    uh_e[388] = 3;
    uh_e[389] = 3;
    uh_e[390] = 1;
    uh_e[391] = 3;
    uh_e[392] = 3;
    uh_e[393] = 1;
    uh_e[394] = 3;
    uh_e[395] = 3;
    uh_e[396] = 1;
    uh_e[397] = 3;
    uh_e[398] = 3;
    uh_e[399] = 1;
    uh_e[400] = 3;
    uh_e[401] = 3;
    uh_e[402] = 1;
    uh_e[403] = 3;
    uh_e[404] = 3;
    uh_e[405] = 1;
    uh_e[406] = 3;
    uh_e[407] = 3;
    uh_e[408] = 1;
    uh_e[409] = 3;
    uh_e[410] = 3;
    uh_e[411] = 1;
    uh_e[412] = 3;
    uh_e[413] = 3;
    uh_e[414] = 1;
    uh_e[415] = 3;
    uh_e[416] = 3;
    uh_e[417] = 1;
    uh_e[418] = 3;
    uh_e[419] = 3;
    uh_e[420] = 1;
    uh_e[421] = 3;
    uh_e[422] = 3;
    uh_e[423] = 1;
    uh_e[424] = 3;
    uh_e[425] = 3;
    uh_e[426] = 1;
    uh_e[427] = 3;
    uh_e[428] = 3;
    uh_e[429] = 1;
    uh_e[430] = 3;
    uh_e[431] = 3;
    uh_e[432] = 1;
    uh_e[433] = 3;
    uh_e[434] = 3;
    uh_e[435] = 1;
    uh_e[436] = 3;
    uh_e[437] = 3;
    uh_e[438] = 1;
    uh_e[439] = 3;
    uh_e[440] = 3;
    uh_e[441] = 1;
    uh_e[442] = 3;
    uh_e[443] = 3;
    uh_e[444] = 1;
    uh_e[445] = 3;
    uh_e[446] = 3;
    uh_e[447] = 1;
    uh_e[448] = 3;
    uh_e[449] = 3;
    uh_e[450] = 1;
    uh_e[451] = 3;
    uh_e[452] = 3;
    uh_e[453] = 1;
    uh_e[454] = 3;
    uh_e[455] = 3;
    uh_e[456] = 1;
    uh_e[457] = 3;
    uh_e[458] = 3;
    uh_e[459] = 1;
    uh_e[460] = 3;
    uh_e[461] = 3;
    uh_e[462] = 1;
    uh_e[463] = 3;
    uh_e[464] = 3;
    uh_e[465] = 1;
    uh_e[466] = 3;
    uh_e[467] = 3;
    uh_e[468] = 1;
    uh_e[469] = 3;
    uh_e[470] = 3;
    uh_e[471] = 1;
    uh_e[472] = 3;
    uh_e[473] = 3;
    uh_e[474] = 1;
    uh_e[475] = 3;
    uh_e[476] = 3;
    uh_e[477] = 1;
    uh_e[478] = 3;
    uh_e[479] = 3;

    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "nl_constr_h_fun_jac", &capsule->nl_constr_h_e_fun_jac);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "nl_constr_h_fun", &capsule->nl_constr_h_e_fun);
    
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "lh", lh_e);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, N, "uh", uh_e);
    free(luh_e);


}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 6
 */
void env_0_i_0_dempc_acados_create_6_set_opts(env_0_i_0_dempc_solver_capsule* capsule)
{
    const int N = capsule->nlp_solver_plan->N;
    ocp_nlp_config* nlp_config = capsule->nlp_config;
    ocp_nlp_dims* nlp_dims = capsule->nlp_dims;
    void *nlp_opts = capsule->nlp_opts;

    /************************************************
    *  opts
    ************************************************/


    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "globalization", "fixed_step");int full_step_dual = 0;
    ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "full_step_dual", &full_step_dual);

    double nlp_solver_step_length = 1;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "step_length", &nlp_solver_step_length);

    double levenberg_marquardt = 1;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "levenberg_marquardt", &levenberg_marquardt);

    /* options QP solver */

    int nlp_solver_ext_qp_res = 1;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "ext_qp_res", &nlp_solver_ext_qp_res);
    // set HPIPM mode: should be done before setting other QP solver options
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "qp_hpipm_mode", "BALANCE");



    int qp_solver_iter_max = 50;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "qp_iter_max", &qp_solver_iter_max);


    int qp_solver_warm_start = 1;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "qp_warm_start", &qp_solver_warm_start);int print_level = 0;
    ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "print_level", &print_level);

    int ext_cost_num_hess = 0;
    for (int i = 0; i < N; i++)
    {
        ocp_nlp_solver_opts_set_at_stage(nlp_config, nlp_opts, i, "cost_numerical_hessian", &ext_cost_num_hess);
    }
    ocp_nlp_solver_opts_set_at_stage(nlp_config, nlp_opts, N, "cost_numerical_hessian", &ext_cost_num_hess);
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 7
 */
void env_0_i_0_dempc_acados_create_7_set_nlp_out(env_0_i_0_dempc_solver_capsule* capsule)
{
    const int N = capsule->nlp_solver_plan->N;
    ocp_nlp_config* nlp_config = capsule->nlp_config;
    ocp_nlp_dims* nlp_dims = capsule->nlp_dims;
    ocp_nlp_out* nlp_out = capsule->nlp_out;

    // initialize primal solution
    double* xu0 = calloc(NX+NU, sizeof(double));
    double* x0 = xu0;

    // initialize with x0
    


    double* u0 = xu0 + NX;

    for (int i = 0; i < N; i++)
    {
        // x0
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "x", x0);
        // u0
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "u", u0);
    }
    ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, N, "x", x0);
    free(xu0);
}


/**
 * Internal function for env_0_i_0_dempc_acados_create: step 8
 */
//void env_0_i_0_dempc_acados_create_8_create_solver(env_0_i_0_dempc_solver_capsule* capsule)
//{
//    capsule->nlp_solver = ocp_nlp_solver_create(capsule->nlp_config, capsule->nlp_dims, capsule->nlp_opts);
//}

/**
 * Internal function for env_0_i_0_dempc_acados_create: step 9
 */
int env_0_i_0_dempc_acados_create_9_precompute(env_0_i_0_dempc_solver_capsule* capsule) {
    int status = ocp_nlp_precompute(capsule->nlp_solver, capsule->nlp_in, capsule->nlp_out);

    if (status != ACADOS_SUCCESS) {
        printf("\nocp_nlp_precompute failed!\n\n");
        exit(1);
    }

    return status;
}


int env_0_i_0_dempc_acados_create_with_discretization(env_0_i_0_dempc_solver_capsule* capsule, int N, double* new_time_steps)
{
    // If N does not match the number of shooting intervals used for code generation, new_time_steps must be given.
    if (N != ENV_0_I_0_DEMPC_N && !new_time_steps) {
        fprintf(stderr, "env_0_i_0_dempc_acados_create_with_discretization: new_time_steps is NULL " \
            "but the number of shooting intervals (= %d) differs from the number of " \
            "shooting intervals (= %d) during code generation! Please provide a new vector of time_stamps!\n", \
             N, ENV_0_I_0_DEMPC_N);
        return 1;
    }

    // number of expected runtime parameters
    capsule->nlp_np = NP;

    // 1) create and set nlp_solver_plan; create nlp_config
    capsule->nlp_solver_plan = ocp_nlp_plan_create(N);
    env_0_i_0_dempc_acados_create_1_set_plan(capsule->nlp_solver_plan, N);
    capsule->nlp_config = ocp_nlp_config_create(*capsule->nlp_solver_plan);

    // 3) create and set dimensions
    capsule->nlp_dims = env_0_i_0_dempc_acados_create_2_create_and_set_dimensions(capsule);
    env_0_i_0_dempc_acados_create_3_create_and_set_functions(capsule);

    // 4) set default parameters in functions
    env_0_i_0_dempc_acados_create_4_set_default_parameters(capsule);

    // 5) create and set nlp_in
    capsule->nlp_in = ocp_nlp_in_create(capsule->nlp_config, capsule->nlp_dims);
    env_0_i_0_dempc_acados_create_5_set_nlp_in(capsule, N, new_time_steps);

    // 6) create and set nlp_opts
    capsule->nlp_opts = ocp_nlp_solver_opts_create(capsule->nlp_config, capsule->nlp_dims);
    env_0_i_0_dempc_acados_create_6_set_opts(capsule);

    // 7) create and set nlp_out
    // 7.1) nlp_out
    capsule->nlp_out = ocp_nlp_out_create(capsule->nlp_config, capsule->nlp_dims);
    // 7.2) sens_out
    capsule->sens_out = ocp_nlp_out_create(capsule->nlp_config, capsule->nlp_dims);
    env_0_i_0_dempc_acados_create_7_set_nlp_out(capsule);

    // 8) create solver
    capsule->nlp_solver = ocp_nlp_solver_create(capsule->nlp_config, capsule->nlp_dims, capsule->nlp_opts);
    //env_0_i_0_dempc_acados_create_8_create_solver(capsule);

    // 9) do precomputations
    int status = env_0_i_0_dempc_acados_create_9_precompute(capsule);

    return status;
}

/**
 * This function is for updating an already initialized solver with a different number of qp_cond_N. It is useful for code reuse after code export.
 */
int env_0_i_0_dempc_acados_update_qp_solver_cond_N(env_0_i_0_dempc_solver_capsule* capsule, int qp_solver_cond_N)
{
    printf("\nacados_update_qp_solver_cond_N() failed, since no partial condensing solver is used!\n\n");
    // Todo: what is an adequate behavior here?
    exit(1);
    return -1;
}


int env_0_i_0_dempc_acados_reset(env_0_i_0_dempc_solver_capsule* capsule, int reset_qp_solver_mem)
{

    // set initialization to all zeros

    const int N = capsule->nlp_solver_plan->N;
    ocp_nlp_config* nlp_config = capsule->nlp_config;
    ocp_nlp_dims* nlp_dims = capsule->nlp_dims;
    ocp_nlp_out* nlp_out = capsule->nlp_out;
    ocp_nlp_in* nlp_in = capsule->nlp_in;
    ocp_nlp_solver* nlp_solver = capsule->nlp_solver;

    int nx, nu, nv, ns, nz, ni, dim;

    double* buffer = calloc(NX+NU+NZ+2*NS+2*NSN+NBX+NBU+NG+NH+NPHI+NBX0+NBXN+NHN+NPHIN+NGN, sizeof(double));

    for(int i=0; i<N+1; i++)
    {
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "x", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "u", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "sl", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "su", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "lam", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "t", buffer);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "z", buffer);
        if (i<N)
        {
            ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, i, "pi", buffer);
        }
    }

    free(buffer);
    return 0;
}




int env_0_i_0_dempc_acados_update_params(env_0_i_0_dempc_solver_capsule* capsule, int stage, double *p, int np)
{
    int solver_status = 0;

    int casadi_np = 1450;
    if (casadi_np != np) {
        printf("acados_update_params: trying to set %i parameters for external functions."
            " External function has %i parameters. Exiting.\n", np, casadi_np);
        exit(1);
    }

    const int N = capsule->nlp_solver_plan->N;
    if (stage < N && stage >= 0)
    {
        capsule->discr_dyn_phi_fun[stage].set_param(capsule->discr_dyn_phi_fun+stage, p);
        capsule->discr_dyn_phi_fun_jac_ut_xt[stage].set_param(capsule->discr_dyn_phi_fun_jac_ut_xt+stage, p);

        // constraints
    
        capsule->nl_constr_h_fun_jac[stage].set_param(capsule->nl_constr_h_fun_jac+stage, p);
        capsule->nl_constr_h_fun[stage].set_param(capsule->nl_constr_h_fun+stage, p);

        // cost
        if (stage == 0)
        {
            capsule->ext_cost_0_fun.set_param(&capsule->ext_cost_0_fun, p);
            capsule->ext_cost_0_fun_jac.set_param(&capsule->ext_cost_0_fun_jac, p);
            capsule->ext_cost_0_fun_jac_hess.set_param(&capsule->ext_cost_0_fun_jac_hess, p);
        
        }
        else // 0 < stage < N
        {
            capsule->ext_cost_fun[stage-1].set_param(capsule->ext_cost_fun+stage-1, p);
            capsule->ext_cost_fun_jac[stage-1].set_param(capsule->ext_cost_fun_jac+stage-1, p);
            capsule->ext_cost_fun_jac_hess[stage-1].set_param(capsule->ext_cost_fun_jac_hess+stage-1, p);
        }
    }

    else // stage == N
    {
        // terminal shooting node has no dynamics
        // cost
        capsule->ext_cost_e_fun.set_param(&capsule->ext_cost_e_fun, p);
        capsule->ext_cost_e_fun_jac.set_param(&capsule->ext_cost_e_fun_jac, p);
        capsule->ext_cost_e_fun_jac_hess.set_param(&capsule->ext_cost_e_fun_jac_hess, p);
    
        // constraints
    
        capsule->nl_constr_h_e_fun_jac.set_param(&capsule->nl_constr_h_e_fun_jac, p);
        capsule->nl_constr_h_e_fun.set_param(&capsule->nl_constr_h_e_fun, p);
    
    }

    return solver_status;
}


int env_0_i_0_dempc_acados_update_params_sparse(env_0_i_0_dempc_solver_capsule * capsule, int stage, int *idx, double *p, int n_update)
{
    int solver_status = 0;

    int casadi_np = 1450;
    if (casadi_np < n_update) {
        printf("env_0_i_0_dempc_acados_update_params_sparse: trying to set %d parameters for external functions."
            " External function has %d parameters. Exiting.\n", n_update, casadi_np);
        exit(1);
    }
    // for (int i = 0; i < n_update; i++)
    // {
    //     if (idx[i] > casadi_np) {
    //         printf("env_0_i_0_dempc_acados_update_params_sparse: attempt to set parameters with index %d, while"
    //             " external functions only has %d parameters. Exiting.\n", idx[i], casadi_np);
    //         exit(1);
    //     }
    //     printf("param %d value %e\n", idx[i], p[i]);
    // }
    const int N = capsule->nlp_solver_plan->N;
    if (stage < N && stage >= 0)
    {
        capsule->discr_dyn_phi_fun[stage].set_param_sparse(capsule->discr_dyn_phi_fun+stage, n_update, idx, p);
        capsule->discr_dyn_phi_fun_jac_ut_xt[stage].set_param_sparse(capsule->discr_dyn_phi_fun_jac_ut_xt+stage, n_update, idx, p);

        // constraints
    
        capsule->nl_constr_h_fun_jac[stage].set_param_sparse(capsule->nl_constr_h_fun_jac+stage, n_update, idx, p);
        capsule->nl_constr_h_fun[stage].set_param_sparse(capsule->nl_constr_h_fun+stage, n_update, idx, p);

        // cost
        if (stage == 0)
        {
            capsule->ext_cost_0_fun.set_param_sparse(&capsule->ext_cost_0_fun, n_update, idx, p);
            capsule->ext_cost_0_fun_jac.set_param_sparse(&capsule->ext_cost_0_fun_jac, n_update, idx, p);
            capsule->ext_cost_0_fun_jac_hess.set_param_sparse(&capsule->ext_cost_0_fun_jac_hess, n_update, idx, p);
        
        }
        else // 0 < stage < N
        {
            capsule->ext_cost_fun[stage-1].set_param_sparse(capsule->ext_cost_fun+stage-1, n_update, idx, p);
            capsule->ext_cost_fun_jac[stage-1].set_param_sparse(capsule->ext_cost_fun_jac+stage-1, n_update, idx, p);
            capsule->ext_cost_fun_jac_hess[stage-1].set_param_sparse(capsule->ext_cost_fun_jac_hess+stage-1, n_update, idx, p);
        }
    }

    else // stage == N
    {
        // terminal shooting node has no dynamics
        // cost
        capsule->ext_cost_e_fun.set_param_sparse(&capsule->ext_cost_e_fun, n_update, idx, p);
        capsule->ext_cost_e_fun_jac.set_param_sparse(&capsule->ext_cost_e_fun_jac, n_update, idx, p);
        capsule->ext_cost_e_fun_jac_hess.set_param_sparse(&capsule->ext_cost_e_fun_jac_hess, n_update, idx, p);
    
        // constraints
    
        capsule->nl_constr_h_e_fun_jac.set_param_sparse(&capsule->nl_constr_h_e_fun_jac, n_update, idx, p);
        capsule->nl_constr_h_e_fun.set_param_sparse(&capsule->nl_constr_h_e_fun, n_update, idx, p);
    
    }


    return 0;
}

int env_0_i_0_dempc_acados_solve(env_0_i_0_dempc_solver_capsule* capsule)
{
    // solve NLP
    int solver_status = ocp_nlp_solve(capsule->nlp_solver, capsule->nlp_in, capsule->nlp_out);

    return solver_status;
}


int env_0_i_0_dempc_acados_free(env_0_i_0_dempc_solver_capsule* capsule)
{
    // before destroying, keep some info
    const int N = capsule->nlp_solver_plan->N;
    // free memory
    ocp_nlp_solver_opts_destroy(capsule->nlp_opts);
    ocp_nlp_in_destroy(capsule->nlp_in);
    ocp_nlp_out_destroy(capsule->nlp_out);
    ocp_nlp_out_destroy(capsule->sens_out);
    ocp_nlp_solver_destroy(capsule->nlp_solver);
    ocp_nlp_dims_destroy(capsule->nlp_dims);
    ocp_nlp_config_destroy(capsule->nlp_config);
    ocp_nlp_plan_destroy(capsule->nlp_solver_plan);

    /* free external function */
    // dynamics
    for (int i = 0; i < N; i++)
    {
        external_function_param_casadi_free(&capsule->discr_dyn_phi_fun[i]);
        external_function_param_casadi_free(&capsule->discr_dyn_phi_fun_jac_ut_xt[i]);
    }
    free(capsule->discr_dyn_phi_fun);
    free(capsule->discr_dyn_phi_fun_jac_ut_xt);

    // cost
    external_function_param_casadi_free(&capsule->ext_cost_0_fun);
    external_function_param_casadi_free(&capsule->ext_cost_0_fun_jac);
    external_function_param_casadi_free(&capsule->ext_cost_0_fun_jac_hess);
    for (int i = 0; i < N - 1; i++)
    {
        external_function_param_casadi_free(&capsule->ext_cost_fun[i]);
        external_function_param_casadi_free(&capsule->ext_cost_fun_jac[i]);
        external_function_param_casadi_free(&capsule->ext_cost_fun_jac_hess[i]);
    }
    free(capsule->ext_cost_fun);
    free(capsule->ext_cost_fun_jac);
    free(capsule->ext_cost_fun_jac_hess);
    external_function_param_casadi_free(&capsule->ext_cost_e_fun);
    external_function_param_casadi_free(&capsule->ext_cost_e_fun_jac);
    external_function_param_casadi_free(&capsule->ext_cost_e_fun_jac_hess);

    // constraints
    for (int i = 0; i < N; i++)
    {
        external_function_param_casadi_free(&capsule->nl_constr_h_fun_jac[i]);
        external_function_param_casadi_free(&capsule->nl_constr_h_fun[i]);
    }
    free(capsule->nl_constr_h_fun_jac);
    free(capsule->nl_constr_h_fun);
    external_function_param_casadi_free(&capsule->nl_constr_h_e_fun_jac);
    external_function_param_casadi_free(&capsule->nl_constr_h_e_fun);

    return 0;
}


void env_0_i_0_dempc_acados_print_stats(env_0_i_0_dempc_solver_capsule* capsule)
{
    int sqp_iter, stat_m, stat_n, tmp_int;
    ocp_nlp_get(capsule->nlp_config, capsule->nlp_solver, "sqp_iter", &sqp_iter);
    ocp_nlp_get(capsule->nlp_config, capsule->nlp_solver, "stat_n", &stat_n);
    ocp_nlp_get(capsule->nlp_config, capsule->nlp_solver, "stat_m", &stat_m);

    
    double stat[1200];
    ocp_nlp_get(capsule->nlp_config, capsule->nlp_solver, "statistics", stat);

    int nrow = sqp_iter+1 < stat_m ? sqp_iter+1 : stat_m;

    printf("iter\tres_stat\tres_eq\t\tres_ineq\tres_comp\tqp_stat\tqp_iter\talpha");
    if (stat_n > 8)
        printf("\t\tqp_res_stat\tqp_res_eq\tqp_res_ineq\tqp_res_comp");
    printf("\n");
    printf("iter\tqp_stat\tqp_iter\n");
    for (int i = 0; i < nrow; i++)
    {
        for (int j = 0; j < stat_n + 1; j++)
        {
            tmp_int = (int) stat[i + j * nrow];
            printf("%d\t", tmp_int);
        }
        printf("\n");
    }
}

int env_0_i_0_dempc_acados_custom_update(env_0_i_0_dempc_solver_capsule* capsule, double* data, int data_len)
{
    printf("\ndummy function that can be called in between solver calls to update parameters or numerical data efficiently in C.\n");
    printf("nothing set yet..\n");
    return 1;

}



ocp_nlp_in *env_0_i_0_dempc_acados_get_nlp_in(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_in; }
ocp_nlp_out *env_0_i_0_dempc_acados_get_nlp_out(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_out; }
ocp_nlp_out *env_0_i_0_dempc_acados_get_sens_out(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->sens_out; }
ocp_nlp_solver *env_0_i_0_dempc_acados_get_nlp_solver(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_solver; }
ocp_nlp_config *env_0_i_0_dempc_acados_get_nlp_config(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_config; }
void *env_0_i_0_dempc_acados_get_nlp_opts(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_opts; }
ocp_nlp_dims *env_0_i_0_dempc_acados_get_nlp_dims(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_dims; }
ocp_nlp_plan_t *env_0_i_0_dempc_acados_get_nlp_plan(env_0_i_0_dempc_solver_capsule* capsule) { return capsule->nlp_solver_plan; }

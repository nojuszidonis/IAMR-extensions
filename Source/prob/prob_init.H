#ifndef PROB_INIT_H_
#define PROB_INIT_H_

#include <AMReX.H>
#include <AMReX_Box.H>
#include <AMReX_REAL.H>


// This header is included by NavierStokes.H.  These are members of NavierStokes

//
// struct to hold initial conditions parameters
//
struct InitialConditions {
    amrex::Real density = 1.0;

    amrex::Real v_x = 0.;
    amrex::Real v_y = 0.;
    amrex::Real v_z = 0.;

    amrex::Real blob_radius = 0.1;

    amrex::Real blob_x = 0.;
    amrex::Real blob_y = 0.;
    amrex::Real blob_z = 0.;

    amrex::Real interface_width = 1.0;

    // Parameters for use in multiple setups
    amrex::Real a = 1.0;
    amrex::Real b = 1.0;
    amrex::Real c = 1.0;

    // for DoubleShearLayer
    int direction = 0;

    // for Rayleigh-Taylor
    amrex::Real rho_1 = 1.0;
    amrex::Real rho_2 = 2.0;
    amrex::Real tra_1 = 0.0;
    amrex::Real tra_2 = 1.0;
    amrex::Real pertamp = 1.0;

    // for convected vortex
    int meanFlowDir = 0;
    amrex::Real meanFlowMag = 0.0;
    amrex::Real forcevort = 6.0;
};

//
// Problem initialization functions
//
void prob_initData();

static void init_bubble(amrex::Box const& vbx,
                        amrex::Array4<amrex::Real> const& press,
                        amrex::Array4<amrex::Real> const& vel,
                        amrex::Array4<amrex::Real> const& scal,
                        int nscal,
                        amrex::Box const& domain,
                        amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                        amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                        amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                        InitialConditions IC);

static void init_heatedplate(amrex::Box const& vbx,
                             amrex::Array4<amrex::Real> const& press,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& scal,
                             int nscal,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                             InitialConditions IC);

static void init_heatedplate2(amrex::Box const& vbx,
                              amrex::Array4<amrex::Real> const& press,
                              amrex::Array4<amrex::Real> const& vel,
                              amrex::Array4<amrex::Real> const& scal,
                              int nscal,
                              amrex::Box const& domain,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                              InitialConditions IC);

static void init_newTWOPHASE(amrex::Box const& vbx,
                             amrex::Array4<amrex::Real> const& press,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& scal,
                             int nscal,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                             InitialConditions IC);


static void init_multiphaserayleighbenard(amrex::Box const& vbx,
                                          amrex::Array4<amrex::Real> const& press,
                                          amrex::Array4<amrex::Real> const& vel,
                                          amrex::Array4<amrex::Real> const& scal,
                                          int nscal,
                                          amrex::Box const& domain,
                                          amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                          amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                          amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                          InitialConditions IC);

static void init_mixedconvection(amrex::Box const& vbx,
                                 amrex::Array4<amrex::Real> const& press,
                                 amrex::Array4<amrex::Real> const& vel,
                                 amrex::Array4<amrex::Real> const& scal,
                                 int nscal,
                                 amrex::Box const& domain,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                 InitialConditions IC);

static void init_constant_vel_rho(amrex::Box const& vbx,
                                  amrex::Array4<amrex::Real> const& press,
                                  amrex::Array4<amrex::Real> const& vel,
                                  amrex::Array4<amrex::Real> const& scal,
                                  int nscal,
                                  amrex::Box const& domain,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                  InitialConditions IC);

static void init_Zalesak(amrex::Box const& vbx,
                         amrex::Array4<amrex::Real> const& press,
                         amrex::Array4<amrex::Real> const& vel,
                         amrex::Array4<amrex::Real> const& scal,
                         int nscal,
                         amrex::Box const& domain,
                         amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                         amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                         amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                         InitialConditions IC);

static void init_jump(amrex::Box const& vbx,
                      amrex::Array4<amrex::Real> const& press,
                      amrex::Array4<amrex::Real> const& vel,
                      amrex::Array4<amrex::Real> const& scal,
                      int nscal,
                      amrex::Box const& domain,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                      InitialConditions IC);

static void init_DoubleShearLayer(amrex::Box const& vbx,
                                  amrex::Array4<amrex::Real> const& press,
                                  amrex::Array4<amrex::Real> const& vel,
                                  amrex::Array4<amrex::Real> const& scal,
                                  int nscal,
                                  amrex::Box const& domain,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                  InitialConditions IC);

static void init_BasicImmersedBoundary(amrex::Box const& vbx,
                                       amrex::Array4<amrex::Real> const& press,
                                       amrex::Array4<amrex::Real> const& vel,
                                       amrex::Array4<amrex::Real> const& scal,
                                       int nscal,
                                       amrex::Box const& domain,
                                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                       InitialConditions IC, amrex::Real velocity_x, amrex::Real velocity_y);

static void init_RayleighTaylor(amrex::Box const& vbx,
                                amrex::Array4<amrex::Real> const& press,
                                amrex::Array4<amrex::Real> const& vel,
                                amrex::Array4<amrex::Real> const& scal,
                                int nscal,
                                amrex::Box const& domain,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                InitialConditions IC);

static void init_RayleighTaylorVOF(amrex::Box const& vbx,
                                   amrex::Array4<amrex::Real> const& press,
                                   amrex::Array4<amrex::Real> const& vel,
                                   amrex::Array4<amrex::Real> const& scal,
                                   int nscal,
                                   amrex::Box const& domain,
                                   amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                   amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                   amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);


static void init_heatdiffusion(amrex::Box const& vbx,
                               amrex::Array4<amrex::Real> const& /*press*/,
                               amrex::Array4<amrex::Real> const& vel,
                               amrex::Array4<amrex::Real> const& scal,
                               const int nscal,
                               amrex::Box const& domain,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& /*probhi*/,
                               InitialConditions IC);

static void init_WaterBlobVOF(amrex::Box const& vbx,
                              amrex::Array4<amrex::Real> const& /*press*/,
                              amrex::Array4<amrex::Real> const& /*vel*/,
                              amrex::Array4<amrex::Real> const& scal,
                              const int nscal,
                              amrex::Box const& domain,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

static void init_TwoFluidVOF(amrex::Box const& vbx,
                             amrex::Array4<amrex::Real> const& /*press*/,
                             amrex::Array4<amrex::Real> const& /*vel*/,
                             amrex::Array4<amrex::Real> const& scal,
                             const int nscal,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

static void init_TaylorGreen(amrex::Box const& vbx,
                             amrex::Array4<amrex::Real> const& press,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& scal,
                             int nscal,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                             InitialConditions IC);

static void init_Euler(amrex::Box const& vbx,
                       amrex::Array4<amrex::Real> const& press,
                       amrex::Array4<amrex::Real> const& vel,
                       amrex::Array4<amrex::Real> const& scal,
                       int nscal,
                       amrex::Box const& domain,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                       InitialConditions IC);

static void init_ConvectedVortex(amrex::Box const& vbx,
                                 amrex::Array4<amrex::Real> const& press,
                                 amrex::Array4<amrex::Real> const& vel,
                                 amrex::Array4<amrex::Real> const& scal,
                                 int nscal,
                                 amrex::Box const& domain,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                 InitialConditions IC);

//
// Problems parameters, to be read from inputs file
//
static int probtype;

#endif

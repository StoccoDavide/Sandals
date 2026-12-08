/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Sandals project is distributed under the BSD 2-Clause License.                            *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#ifndef SANDALS_OPTIMAL_CONTROL_HH
#define SANDALS_OPTIMAL_CONTROL_HH

#include <Sandals.hh>
#include <Sandals/FiniteDifferences.hh>
#include <Sandals/System/Controlled.hh>

namespace Sandals
{

  /*\
   |    ___        _   _                 _  ____            _             _
   |   / _ \ _ __ | |_(_)_ __ ___   __ _| |/ ___|___  _ __ | |_ _ __ ___ | |
   |  | | | | '_ \| __| | '_ ` _ \ / _` | | |   / _ \| '_ \| __| '__/ _ \| |
   |  | |_| | |_) | |_| | | | | | | (_| | | |__| (_) | | | | |_| | | (_) | |
   |   \___/| .__/ \__|_|_| |_| |_|\__,_|_|\____\___/|_| |_|\__|_|  \___/|_|
   |        |_|
  \*/

  /**
  * \brief Class container for an optimal control problem (OCP) of ODEs/DAEs.
  *
  * Class container for an optimal control problem with fixed initial and final times of the type
  *
  * \f[
  * \begin{array}{ll}
  * \min & \phi(\mathbf{x}(t_0), \mathbf{x}(t_f), \mathbf{p}) + \displaystyle\int_{t_0}^{t_f}
  * L(\mathbf{x}(t), \mathbf{u}(t), \mathbf{p}, t) \, \mathrm{d}t \\
  * \text{s.t.} & \mathbf{F}(\mathbf{x}, \mathbf{x}^{\prime}, \mathbf{u}, \mathbf{p}, t) = \mathbf{0} \\
  * & \mathbf{b}_{\text{lo}} \leq \mathbf{b}(\mathbf{x}(t_0), \mathbf{x}(t_f), \mathbf{p}) \leq \mathbf{b}_{\text{up}} \\
  * & \mathbf{g}_{\text{lo}} \leq \mathbf{g}(\mathbf{x}, \mathbf{u}, \mathbf{p}, t) \leq \mathbf{g}_{\text{up}} \\
  * & \mathbf{q}_{\text{lo}} \leq \mathbf{q}(\mathbf{x}, \mathbf{p}, t) \leq \mathbf{q}_{\text{up}} \\
  * & \mathbf{x}_{\text{lo}} \leq \mathbf{x} \leq \mathbf{x}_{\text{up}}, \quad
  * \mathbf{u}_{\text{lo}} \leq \mathbf{u} \leq \mathbf{u}_{\text{up}}, \quad
  * \mathbf{p}_{\text{lo}} \leq \mathbf{p} \leq \mathbf{p}_{\text{up}} \text{,}
  * \end{array}
  * \f]
  *
  * where the static parameters \f$ \mathbf{p} \in \mathbb{R}^{N_p} \f$ (none by default) are constant
  * over the horizon, as in Huber, Gerdts and Bertolazzi (2018). They serve, e.g., the free final time,
  * by the time scaling \f$ t = t_0 + p\,\tau \f$ on a fixed interval of \f$ \tau \f$ (with \f$
  * \mathbf{F} = \mathbf{x}_{\tau}^{\prime} - p\,\mathbf{f}(\mathbf{x}, \mathbf{u}, t) \f$), or design
  * variables.
  *
  * Only the functions values are mandatory when the corresponding terms are present. All first and
  * second derivatives default to central finite differences, override them to provide the exact ones.
  * Every term defaults to "absent" (zero cost, no boundary conditions, no path or state constraints).
  * The path constraints \f$ \mathbf{g} \f$ are meant for the mixed constraints (with the controls or
  * the algebraic states), the pure state constraints \f$ \mathbf{q} \f$ for those on the (differential)
  * states only, which the transcriptions impose at the mesh nodes (see state_constraints_number()).
  *
  * The invariants of the system, if any, are enforced by the transcription at every mesh node after
  * the first one (see Sandals::Collocation); the boundary conditions must make the initial states
  * consistent with them. They do not depend on the parameters: they describe the manifold of the
  * system, which a time scaling or a design variable of the problem does not change.
  *
  * <b>Parameters.</b> The transcriptions evaluate the problem through its <em>parametric</em>
  * interface, the functions of the parameters (parametric_dae(), parametric_mayer(),
  * parametric_lagrange(), parametric_boundary_conditions(), parametric_path_constraints(),
  * parametric_state_constraints(), and their derivatives). Without parameters (\f$ N_p = 0 \f$, the
  * default) it forwards to the functions without them, and to the system for the dynamics, so that a
  * problem without parameters is written, and evaluated, exactly as before. A problem with parameters
  * overrides the parametric functions in which they appear, with their derivatives in the arguments
  * extended by \f$ \mathbf{p} \f$ (appended last). Their defaults evaluate the functions without
  * parameters (which then do not depend on them), and their derivatives are central finite
  * differences of the parametric values, so that they stay consistent with any override. The
  * parametric functions have their own names, rather than overloading the functions without
  * parameters, so that a derived class overriding one of them does not hide the others (and does not
  * trigger the overloaded-virtual warnings).
  * \tparam Real The scalar number type.
  * \tparam N The dimension of the ODE/DAE system.
  * \tparam U The number of controls.
  * \tparam M The number of invariants of the system.
  * \tparam NP The number of static parameters \f$ N_p \f$.
  */
  template <typename Real, Integer N, Integer U, Integer M = 0, Integer NP = 0>
  class OptimalControlProblem
  {
    static_assert(NP >= 0, "Sandals::OptimalControlProblem: the number of parameters must be non-negative.");

  public:
    using System   = Controlled<Real, N, U, M>; /**< Controlled system type. */
    using SystemPtr = typename System::Pointer; /**< Controlled system shared pointer type. */
    using VectorF  = Eigen::Vector<Real, N>; /**< States vector type. */
    using VectorU  = Eigen::Vector<Real, U>; /**< Controls vector type. */
    using VectorB  = Eigen::Vector<Real, 2*N>; /**< Boundary states vector type \f$ [\mathbf{x}_0; \mathbf{x}_f] \f$. */
    using MatrixB  = Eigen::Matrix<Real, 2*N, 2*N>; /**< Boundary states Hessian type. */
    using VectorP  = Eigen::Vector<Real, N+U>; /**< Path variables vector type \f$ [\mathbf{x}; \mathbf{u}] \f$. */
    using MatrixP  = Eigen::Matrix<Real, N+U, N+U>; /**< Path variables Hessian type. */
    using MatrixF  = Eigen::Matrix<Real, N, N>; /**< States Hessian type (of the pure state constraints). */
    using VectorPar = Eigen::Vector<Real, NP>; /**< Static parameters vector type \f$ \mathbf{p} \f$. */
    using VectorBP = Eigen::Vector<Real, 2*N+NP>; /**< Boundary arguments with the parameters \f$ [\mathbf{x}_0; \mathbf{x}_f; \mathbf{p}] \f$. */
    using MatrixBP = Eigen::Matrix<Real, 2*N+NP, 2*N+NP>; /**< Hessian type in the boundary arguments with the parameters. */
    using VectorPP = Eigen::Vector<Real, N+U+NP>; /**< Path arguments with the parameters \f$ [\mathbf{x}; \mathbf{u}; \mathbf{p}] \f$. */
    using MatrixPP = Eigen::Matrix<Real, N+U+NP, N+U+NP>; /**< Hessian type in the path arguments with the parameters. */
    using VectorQP = Eigen::Vector<Real, N+NP>; /**< Pure state constraints arguments with the parameters \f$ [\mathbf{x}; \mathbf{p}] \f$. */
    using MatrixQP = Eigen::Matrix<Real, N+NP, N+NP>; /**< Hessian type in the pure state constraints arguments with the parameters. */
    using VectorW  = Eigen::Vector<Real, 2*N+U+NP>; /**< DAE arguments with the parameters \f$ [\mathbf{x}; \mathbf{x}^{\prime}; \mathbf{u}; \mathbf{p}] \f$. */
    using MatrixJW = Eigen::Matrix<Real, N, 2*N+U+NP>; /**< DAE Jacobian type in its arguments with the parameters. */
    using MatrixW  = Eigen::Matrix<Real, 2*N+U+NP, 2*N+U+NP>; /**< DAE Hessian type in its arguments with the parameters. */
    using VectorX  = Eigen::Vector<Real, Eigen::Dynamic>; /**< Dynamic vector type. */
    using MatrixX  = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>; /**< Dynamic matrix type. */

    static constexpr Real INFTY{std::numeric_limits<Real>::infinity()}; /**< Infinity. */

  private:
    std::string m_name;    /**< Name of the optimal control problem. */
    SystemPtr   m_system;  /**< Controlled ODE/DAE system. */
    Real        m_t_ini;   /**< Initial time. */
    Real        m_t_end;   /**< Final time. */
    VectorF     m_x_lower{VectorF::Constant(-INFTY)}; /**< States lower bounds. */
    VectorF     m_x_upper{VectorF::Constant(INFTY)};  /**< States upper bounds. */
    VectorU     m_u_lower{VectorU::Constant(-INFTY)}; /**< Controls lower bounds. */
    VectorU     m_u_upper{VectorU::Constant(INFTY)};  /**< Controls upper bounds. */
    VectorF     m_x_nominal{VectorF::Ones()};         /**< Typical magnitudes of the states. */
    VectorU     m_u_nominal{VectorU::Ones()};         /**< Typical magnitudes of the controls. */
    VectorPar   m_p_lower{VectorPar::Constant(-INFTY)}; /**< Parameters lower bounds. */
    VectorPar   m_p_upper{VectorPar::Constant(INFTY)};  /**< Parameters upper bounds. */
    VectorPar   m_p_nominal{VectorPar::Ones()};         /**< Typical magnitudes of the parameters. */

    static VectorF head(VectorB const & z) {return z.template head<N>();}
    static VectorF tail(VectorB const & z) {return z.template tail<N>();}
    static VectorF state(VectorP const & z) {return z.template head<N>();}
    static VectorU control(VectorP const & z) {return z.template tail<U>();}

    // Splitting and joining of the arguments extended by the parameters (appended last). The names
    // differ by argument list, since some of the fixed-size types coincide (e.g., when N = U).
    template <typename V> static VectorPar parameters(V const & w) {return w.template tail<NP>();}
    static VectorF boundary_ini(VectorBP const & w) {return w.template head<N>();}
    static VectorF boundary_end(VectorBP const & w) {return w.template segment<N>(N);}
    static VectorF path_state(VectorPP const & w) {return w.template head<N>();}
    static VectorU path_control(VectorPP const & w) {return w.template segment<U>(N);}
    static VectorF dae_state(VectorW const & w) {return w.template head<N>();}
    static VectorF dae_state_dot(VectorW const & w) {return w.template segment<N>(N);}
    static VectorU dae_control(VectorW const & w) {return w.template segment<U>(2*N);}
    static VectorBP join_boundary(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p)
    {VectorBP w; w << x_ini, x_end, p; return w;}
    static VectorPP join_path(VectorF const & x, VectorU const & u, VectorPar const & p)
    {VectorPP w; w << x, u, p; return w;}
    static VectorQP join_state(VectorF const & x, VectorPar const & p) {VectorQP w; w << x, p; return w;}
    static VectorW join_dae(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p)
    {VectorW w; w << x, x_dot, u, p; return w;}

  public:
    /**
    * Class constructor for the optimal control problem.
    * \param[in] t_name The name of the problem.
    * \param[in] t_system The controlled ODE/DAE system.
    * \param[in] t_t_ini The initial time \f$ t_0 \f$.
    * \param[in] t_t_end The final time \f$ t_f \f$.
    */
    OptimalControlProblem(std::string t_name, SystemPtr t_system, Real const t_t_ini, Real const t_t_end)
      : m_name(t_name), m_system(t_system), m_t_ini(t_t_ini), m_t_end(t_t_end)
    {
      SANDALS_ASSERT(t_t_end > t_t_ini, "Sandals::OptimalControlProblem: final time must be greater than initial time.");
    }

    /**
    * Class destructor.
    */
    virtual ~OptimalControlProblem() {}

    /** \return The name of the problem. */
    std::string const & name() const {return this->m_name;}

    /** \return The controlled ODE/DAE system. */
    SystemPtr const & system() const {return this->m_system;}

    /** \return The initial time \f$ t_0 \f$. */
    Real t_ini() const {return this->m_t_ini;}

    /** \return The final time \f$ t_f \f$. */
    Real t_end() const {return this->m_t_end;}

    /** \return The states lower bounds. */
    VectorF const & x_lower() const {return this->m_x_lower;}

    /** \return The states upper bounds. */
    VectorF const & x_upper() const {return this->m_x_upper;}

    /** \return The controls lower bounds. */
    VectorU const & u_lower() const {return this->m_u_lower;}

    /** \return The controls upper bounds. */
    VectorU const & u_upper() const {return this->m_u_upper;}

    /**
    * Set the states bounds (use infinity for unbounded components).
    * \param[in] t_lower The states lower bounds.
    * \param[in] t_upper The states upper bounds.
    */
    void x_bounds(VectorF const & t_lower, VectorF const & t_upper) {this->m_x_lower = t_lower; this->m_x_upper = t_upper;}

    /**
    * Set the controls bounds (use infinity for unbounded components).
    * \param[in] t_lower The controls lower bounds.
    * \param[in] t_upper The controls upper bounds.
    */
    void u_bounds(VectorU const & t_lower, VectorU const & t_upper) {this->m_u_lower = t_lower; this->m_u_upper = t_upper;}

    /**
    * Set the typical magnitudes of the states and of the controls (default one). The transcriptions
    * scale the variables and the constraints by them, so that the solver works on quantities of order
    * one, and its tolerances are relative to these magnitudes.
    * \param[in] t_x_nominal The states magnitudes (positive).
    * \param[in] t_u_nominal The controls magnitudes (positive).
    */
    void nominal(VectorF const & t_x_nominal, VectorU const & t_u_nominal)
    {
      SANDALS_ASSERT((t_x_nominal.array() > 0.0).all() && (t_u_nominal.array() > 0.0).all(),
        "Sandals::OptimalControlProblem::nominal(...): the magnitudes must be positive.");
      this->m_x_nominal = t_x_nominal;
      this->m_u_nominal = t_u_nominal;
    }

    /** \return The typical magnitudes of the states. */
    VectorF const & x_nominal() const {return this->m_x_nominal;}

    /** \return The typical magnitudes of the controls. */
    VectorU const & u_nominal() const {return this->m_u_nominal;}

    /*\
     |  Static parameters
    \*/

    /** \return The number of static parameters \f$ N_p \f$. */
    static constexpr Integer parameters_number() {return NP;}

    /** \return The parameters lower bounds. */
    VectorPar const & p_lower() const {return this->m_p_lower;}

    /** \return The parameters upper bounds. */
    VectorPar const & p_upper() const {return this->m_p_upper;}

    /**
    * Set the parameters bounds (use infinity for unbounded components).
    * \param[in] t_lower The parameters lower bounds.
    * \param[in] t_upper The parameters upper bounds.
    */
    void p_bounds(VectorPar const & t_lower, VectorPar const & t_upper) {this->m_p_lower = t_lower; this->m_p_upper = t_upper;}

    /**
    * Set the typical magnitudes of the states, of the controls and of the parameters (default one),
    * see the overload without the parameters.
    * \param[in] t_x_nominal The states magnitudes (positive).
    * \param[in] t_u_nominal The controls magnitudes (positive).
    * \param[in] t_p_nominal The parameters magnitudes (positive).
    */
    void nominal(VectorF const & t_x_nominal, VectorU const & t_u_nominal, VectorPar const & t_p_nominal)
    {
      SANDALS_ASSERT((t_p_nominal.array() > 0.0).all(),
        "Sandals::OptimalControlProblem::nominal(...): the magnitudes must be positive.");
      this->nominal(t_x_nominal, t_u_nominal);
      this->m_p_nominal = t_p_nominal;
    }

    /** \return The typical magnitudes of the parameters. */
    VectorPar const & p_nominal() const {return this->m_p_nominal;}

    /*\
     |  Mayer term
    \*/

    /**
    * Evaluate the Mayer term \f$ \phi(\mathbf{x}_0, \mathbf{x}_f) \f$ (default zero).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \return The Mayer term value.
    */
    virtual Real mayer(VectorF const & /*x_ini*/, VectorF const & /*x_end*/) const {return Real(0.0);}

    /**
    * Evaluate the gradient of the Mayer term with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f] \f$.
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \return The gradient (size \f$ 2N \f$).
    */
    virtual VectorB mayer_gradient(VectorF const & x_ini, VectorF const & x_end) const
    {
      VectorB z; z << x_ini, x_end;
      return finite_differences_gradient<Real, 2*N>([this] (VectorB const & w)
        {return this->mayer(head(w), tail(w));}, z);
    }

    /**
    * Evaluate the Hessian of the Mayer term with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f] \f$.
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \return The (symmetric) Hessian (size \f$ 2N \times 2N \f$).
    */
    virtual MatrixB mayer_hessian(VectorF const & x_ini, VectorF const & x_end) const
    {
      VectorB z; z << x_ini, x_end;
      return finite_differences_hessian<Real, 2*N>([this] (VectorB const & w)
        {return this->mayer_gradient(head(w), tail(w));}, z);
    }

    /*\
     |  Lagrange term
    \*/

    /**
    * Evaluate the Lagrange term \f$ L(\mathbf{x}, \mathbf{u}, t) \f$ (default zero).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Lagrange term value.
    */
    virtual Real lagrange(VectorF const & /*x*/, VectorU const & /*u*/, Real const /*t*/) const {return Real(0.0);}

    /**
    * Evaluate the gradient of the Lagrange term with respect to \f$ [\mathbf{x}; \mathbf{u}] \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The gradient (size \f$ N+U \f$).
    */
    virtual VectorP lagrange_gradient(VectorF const & x, VectorU const & u, Real const t) const
    {
      VectorP z; z << x, u;
      return finite_differences_gradient<Real, N+U>([this, t] (VectorP const & w)
        {return this->lagrange(state(w), control(w), t);}, z);
    }

    /**
    * Evaluate the Hessian of the Lagrange term with respect to \f$ [\mathbf{x}; \mathbf{u}] \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The (symmetric) Hessian (size \f$ (N+U) \times (N+U) \f$).
    */
    virtual MatrixP lagrange_hessian(VectorF const & x, VectorU const & u, Real const t) const
    {
      VectorP z; z << x, u;
      return finite_differences_hessian<Real, N+U>([this, t] (VectorP const & w)
        {return this->lagrange_gradient(state(w), control(w), t);}, z);
    }

    /*\
     |  Boundary conditions
    \*/

    /**
    * Get the number of boundary conditions (default zero).
    * \return The number of boundary conditions.
    */
    virtual Integer boundary_conditions_number() const {return 0;}

    /**
    * Evaluate the boundary conditions \f$ \mathbf{b}(\mathbf{x}_0, \mathbf{x}_f) \f$.
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \return The boundary conditions residual.
    */
    virtual VectorX boundary_conditions(VectorF const & /*x_ini*/, VectorF const & /*x_end*/) const
    {return VectorX::Zero(0);}

    /**
    * Get the boundary conditions lower bounds (default zero, i.e., equality conditions).
    * \return The lower bounds (size \f$ n_b \f$).
    */
    virtual VectorX boundary_conditions_lower() const
    {return VectorX::Zero(this->boundary_conditions_number());}

    /**
    * Get the boundary conditions upper bounds (default zero, i.e., equality conditions).
    * \return The upper bounds (size \f$ n_b \f$).
    */
    virtual VectorX boundary_conditions_upper() const
    {return VectorX::Zero(this->boundary_conditions_number());}

    /**
    * Evaluate the Jacobian of the boundary conditions with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f] \f$.
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \return The Jacobian (size \f$ n_b \times 2N \f$).
    */
    virtual MatrixX boundary_conditions_jacobian(VectorF const & x_ini, VectorF const & x_end) const
    {
      VectorB z; z << x_ini, x_end;
      return finite_differences_jacobian<Real, Eigen::Dynamic, 2*N>([this] (VectorB const & w)
        {return this->boundary_conditions(head(w), tail(w));}, z, this->boundary_conditions_number());
    }

    /**
    * Evaluate the Hessian of the weighted boundary conditions \f$ \boldsymbol{\lambda}^\top\mathbf{b} \f$
    * with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f] \f$.
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_b \f$).
    * \return The (symmetric) Hessian (size \f$ 2N \times 2N \f$).
    */
    virtual MatrixB boundary_conditions_hessian(VectorF const & x_ini, VectorF const & x_end,
      VectorX const & lambda) const
    {
      VectorB z; z << x_ini, x_end;
      return finite_differences_hessian<Real, 2*N>([this, &lambda] (VectorB const & w)
        {return VectorB(this->boundary_conditions_jacobian(head(w), tail(w)).transpose()*lambda);}, z);
    }

    /*\
     |  Path constraints
    \*/

    /**
    * Get the number of path constraints (default zero).
    * \return The number of path constraints.
    */
    virtual Integer path_constraints_number() const {return 0;}

    /**
    * Evaluate the path constraints \f$ \mathbf{g}(\mathbf{x}, \mathbf{u}, t) \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The path constraints value.
    */
    virtual VectorX path_constraints(VectorF const & /*x*/, VectorU const & /*u*/, Real const /*t*/) const
    {return VectorX::Zero(0);}

    /**
    * Get the path constraints lower bounds (default \f$ -\infty \f$).
    * \return The lower bounds (size \f$ n_g \f$).
    */
    virtual VectorX path_constraints_lower() const
    {return VectorX::Constant(this->path_constraints_number(), -INFTY);}

    /**
    * Get the path constraints upper bounds (default zero, i.e., \f$ \mathbf{g} \leq \mathbf{0} \f$).
    * \return The upper bounds (size \f$ n_g \f$).
    */
    virtual VectorX path_constraints_upper() const
    {return VectorX::Zero(this->path_constraints_number());}

    /**
    * Get the lower bounds of the path constraints at the stage points, used by the transcriptions
    * that also impose them there (default: the bounds at the nodes). A row with infinite bounds on
    * both sides is not imposed at the stage points, e.g., an equality meant for the nodes only, and
    * likewise at the nodes (see path_constraints_lower()). A mixed constraint, which contains the
    * controls or the algebraic states, is best imposed at the stage points only (infinite bounds at
    * the nodes): with piecewise-constant controls, a node pairs the states at the end of the previous
    * interval, and the algebraic states of its last stage, with the controls of the next one. Its
    * multipliers then approximate a density, divided by \f$ h_k b_i \f$. A pure state constraint is
    * best imposed at the nodes only, where its multipliers approximate the masses of a measure.
    * \return The lower bounds (size \f$ n_g \f$).
    */
    virtual VectorX stage_path_constraints_lower() const {return this->path_constraints_lower();}

    /**
    * Get the upper bounds of the path constraints at the stage points (default: the bounds at the
    * nodes). See stage_path_constraints_lower().
    * \return The upper bounds (size \f$ n_g \f$).
    */
    virtual VectorX stage_path_constraints_upper() const {return this->path_constraints_upper();}

    /**
    * Evaluate the Jacobian of the path constraints with respect to \f$ [\mathbf{x}; \mathbf{u}] \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Jacobian (size \f$ n_g \times (N+U) \f$).
    */
    virtual MatrixX path_constraints_jacobian(VectorF const & x, VectorU const & u, Real const t) const
    {
      VectorP z; z << x, u;
      return finite_differences_jacobian<Real, Eigen::Dynamic, N+U>([this, t] (VectorP const & w)
        {return this->path_constraints(state(w), control(w), t);}, z, this->path_constraints_number());
    }

    /**
    * Evaluate the Hessian of the weighted path constraints \f$ \boldsymbol{\lambda}^\top\mathbf{g} \f$
    * with respect to \f$ [\mathbf{x}; \mathbf{u}] \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_g \f$).
    * \return The (symmetric) Hessian (size \f$ (N+U) \times (N+U) \f$).
    */
    virtual MatrixP path_constraints_hessian(VectorF const & x, VectorU const & u, Real const t,
      VectorX const & lambda) const
    {
      VectorP z; z << x, u;
      return finite_differences_hessian<Real, N+U>([this, t, &lambda] (VectorP const & w)
        {return VectorP(this->path_constraints_jacobian(state(w), control(w), t).transpose()*lambda);}, z);
    }

    /*\
     |  Pure state constraints
    \*/

    /**
    * Get the number of pure state constraints (default zero).
    *
    * The pure state constraints \f$ \mathbf{q}_{\text{lo}} \leq \mathbf{q}(\mathbf{x}, t) \leq
    * \mathbf{q}_{\text{up}} \f$ depend on the states only (for DAEs, on the differential states only),
    * and are imposed by the transcriptions at the mesh nodes, both ends included. Unlike the mixed
    * constraints, which contain the controls (or the algebraic states) and whose multipliers are
    * densities, the multipliers of a pure state constraint of order one or more are the masses of a
    * measure: they concentrate at the junction and contact points, where the costate jumps by \f$
    * -\mathbf{Jq}_{\mathbf{x}}^\top \f$ times the mass (Huber, Gerdts and Bertolazzi, 2018). At a node
    * they are imposed exactly where such masses live, and are not divided by the step.
    * \return The number of pure state constraints.
    */
    virtual Integer state_constraints_number() const {return 0;}

    /**
    * Evaluate the pure state constraints \f$ \mathbf{q}(\mathbf{x}, t) \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The pure state constraints value.
    */
    virtual VectorX state_constraints(VectorF const & /*x*/, Real const /*t*/) const
    {return VectorX::Zero(0);}

    /**
    * Get the pure state constraints lower bounds (default \f$ -\infty \f$).
    * \return The lower bounds (size \f$ n_q \f$).
    */
    virtual VectorX state_constraints_lower() const
    {return VectorX::Constant(this->state_constraints_number(), -INFTY);}

    /**
    * Get the pure state constraints upper bounds (default zero, i.e., \f$ \mathbf{q} \leq \mathbf{0} \f$).
    * \return The upper bounds (size \f$ n_q \f$).
    */
    virtual VectorX state_constraints_upper() const
    {return VectorX::Zero(this->state_constraints_number());}

    /**
    * Evaluate the Jacobian of the pure state constraints with respect to \f$ \mathbf{x} \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Jacobian (size \f$ n_q \times N \f$).
    */
    virtual MatrixX state_constraints_jacobian(VectorF const & x, Real const t) const
    {
      return finite_differences_jacobian<Real, Eigen::Dynamic, N>([this, t] (VectorF const & w)
        {return this->state_constraints(w, t);}, x, this->state_constraints_number());
    }

    /**
    * Evaluate the Hessian of the weighted pure state constraints \f$ \boldsymbol{\lambda}^\top
    * \mathbf{q} \f$ with respect to \f$ \mathbf{x} \f$.
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_q \f$).
    * \return The (symmetric) Hessian (size \f$ N \times N \f$).
    */
    virtual MatrixF state_constraints_hessian(VectorF const & x, Real const t, VectorX const & lambda) const
    {
      return finite_differences_hessian<Real, N>([this, t, &lambda] (VectorF const & w)
        {return VectorF(this->state_constraints_jacobian(w, t).transpose()*lambda);}, x);
    }

    /*\
     |  Parametric interface: the functions of the static parameters, evaluated by the transcriptions
    \*/

    /**
    * Evaluate the DAE residual \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}^{\prime}, \mathbf{u}, \mathbf{p},
    * t) \f$ (default: the system, which does not depend on the parameters).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] x_dot States derivative \f$ \mathbf{x}^{\prime} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The DAE residual.
    */
    virtual VectorF parametric_dae(VectorF const & x, VectorF const & x_dot, VectorU const & u,
      VectorPar const & /*p*/, Real const t) const
    {return this->m_system->F(x, x_dot, u, t);}

    /**
    * Evaluate the Jacobian of the DAE residual with respect to \f$ [\mathbf{x}; \mathbf{x}^{\prime};
    * \mathbf{u}; \mathbf{p}] \f$. Without parameters it is assembled from the Jacobians of the system,
    * otherwise it defaults to finite differences of parametric_dae().
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] x_dot States derivative \f$ \mathbf{x}^{\prime} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Jacobian (size \f$ N \times (2N+U+N_p) \f$).
    */
    virtual MatrixJW parametric_dae_jacobian(VectorF const & x, VectorF const & x_dot, VectorU const & u,
      VectorPar const & p, Real const t) const
    {
      if constexpr (NP == 0) {
        MatrixJW J;
        J << this->m_system->JF_x(x, x_dot, u, t), this->m_system->JF_x_dot(x, x_dot, u, t),
             this->m_system->JF_u(x, x_dot, u, t);
        return J;
      } else {
        return finite_differences_jacobian<Real, N, 2*N+U+NP>([this, t] (VectorW const & w)
          {return this->parametric_dae(dae_state(w), dae_state_dot(w), dae_control(w), parameters(w), t);},
          join_dae(x, x_dot, u, p));
      }
    }

    /**
    * Evaluate the Hessian of the weighted DAE residual \f$ \boldsymbol{\lambda}^\top\mathbf{F} \f$ with
    * respect to \f$ [\mathbf{x}; \mathbf{x}^{\prime}; \mathbf{u}; \mathbf{p}] \f$. Without parameters it
    * is assembled from the Hessian blocks of the system, otherwise it defaults to finite differences
    * of parametric_dae_jacobian().
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] x_dot States derivative \f$ \mathbf{x}^{\prime} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$.
    * \return The (symmetric) Hessian (size \f$ (2N+U+N_p) \times (2N+U+N_p) \f$).
    */
    virtual MatrixW parametric_dae_hessian(VectorF const & x, VectorF const & x_dot, VectorU const & u,
      VectorPar const & p, Real const t, VectorF const & lambda) const
    {
      if constexpr (NP == 0) {
        SystemPtr const & sys{this->m_system};
        MatrixF const H_x_x{sys->HF_x_x(x, x_dot, u, t, lambda)};
        MatrixF const H_x_xd{sys->HF_x_x_dot(x, x_dot, u, t, lambda)};
        MatrixF const H_xd_xd{sys->HF_x_dot_x_dot(x, x_dot, u, t, lambda)};
        auto const H_x_u{sys->HF_x_u(x, x_dot, u, t, lambda)};
        auto const H_xd_u{sys->HF_x_dot_u(x, x_dot, u, t, lambda)};
        auto const H_u_u{sys->HF_u_u(x, x_dot, u, t, lambda)};
        MatrixW W;
        W << H_x_x,               H_x_xd,               H_x_u,
             H_x_xd.transpose(),  H_xd_xd,              H_xd_u,
             H_x_u.transpose(),   H_xd_u.transpose(),   H_u_u;
        return W;
      } else {
        return finite_differences_hessian<Real, 2*N+U+NP>([this, t, &lambda] (VectorW const & w)
          {return VectorW(this->parametric_dae_jacobian(dae_state(w), dae_state_dot(w), dae_control(w),
            parameters(w), t).transpose()*lambda);}, join_dae(x, x_dot, u, p));
      }
    }

    /**
    * Evaluate the Mayer term \f$ \phi(\mathbf{x}_0, \mathbf{x}_f, \mathbf{p}) \f$ (default: mayer()).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \return The Mayer term value.
    */
    virtual Real parametric_mayer(VectorF const & x_ini, VectorF const & x_end, VectorPar const & /*p*/) const
    {return this->mayer(x_ini, x_end);}

    /**
    * Evaluate the gradient of the Mayer term with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f;
    * \mathbf{p}] \f$ (default: mayer_gradient() without parameters, finite differences otherwise).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \return The gradient (size \f$ 2N+N_p \f$).
    */
    virtual VectorBP parametric_mayer_gradient(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const
    {
      if constexpr (NP == 0) {return this->mayer_gradient(x_ini, x_end);}
      else {
        return finite_differences_gradient<Real, 2*N+NP>([this] (VectorBP const & w)
          {return this->parametric_mayer(boundary_ini(w), boundary_end(w), parameters(w));}, join_boundary(x_ini, x_end, p));
      }
    }

    /**
    * Evaluate the Hessian of the Mayer term with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f;
    * \mathbf{p}] \f$ (default: mayer_hessian() without parameters, finite differences otherwise).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \return The (symmetric) Hessian (size \f$ (2N+N_p) \times (2N+N_p) \f$).
    */
    virtual MatrixBP parametric_mayer_hessian(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const
    {
      if constexpr (NP == 0) {return this->mayer_hessian(x_ini, x_end);}
      else {
        return finite_differences_hessian<Real, 2*N+NP>([this] (VectorBP const & w)
          {return this->parametric_mayer_gradient(boundary_ini(w), boundary_end(w), parameters(w));}, join_boundary(x_ini, x_end, p));
      }
    }

    /**
    * Evaluate the Lagrange term \f$ L(\mathbf{x}, \mathbf{u}, \mathbf{p}, t) \f$ (default: lagrange()).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Lagrange term value.
    */
    virtual Real parametric_lagrange(VectorF const & x, VectorU const & u, VectorPar const & /*p*/, Real const t) const
    {return this->lagrange(x, u, t);}

    /**
    * Evaluate the gradient of the Lagrange term with respect to \f$ [\mathbf{x}; \mathbf{u}; \mathbf{p}]
    * \f$ (default: lagrange_gradient() without parameters, finite differences otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The gradient (size \f$ N+U+N_p \f$).
    */
    virtual VectorPP parametric_lagrange_gradient(VectorF const & x, VectorU const & u, VectorPar const & p, Real const t) const
    {
      if constexpr (NP == 0) {return this->lagrange_gradient(x, u, t);}
      else {
        return finite_differences_gradient<Real, N+U+NP>([this, t] (VectorPP const & w)
          {return this->parametric_lagrange(path_state(w), path_control(w), parameters(w), t);}, join_path(x, u, p));
      }
    }

    /**
    * Evaluate the Hessian of the Lagrange term with respect to \f$ [\mathbf{x}; \mathbf{u}; \mathbf{p}]
    * \f$ (default: lagrange_hessian() without parameters, finite differences otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The (symmetric) Hessian (size \f$ (N+U+N_p) \times (N+U+N_p) \f$).
    */
    virtual MatrixPP parametric_lagrange_hessian(VectorF const & x, VectorU const & u, VectorPar const & p, Real const t) const
    {
      if constexpr (NP == 0) {return this->lagrange_hessian(x, u, t);}
      else {
        return finite_differences_hessian<Real, N+U+NP>([this, t] (VectorPP const & w)
          {return this->parametric_lagrange_gradient(path_state(w), path_control(w), parameters(w), t);}, join_path(x, u, p));
      }
    }

    /**
    * Evaluate the boundary conditions \f$ \mathbf{b}(\mathbf{x}_0, \mathbf{x}_f, \mathbf{p}) \f$
    * (default: boundary_conditions()). Their number and bounds are those of
    * boundary_conditions_number(), boundary_conditions_lower() and boundary_conditions_upper().
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \return The boundary conditions residual.
    */
    virtual VectorX parametric_boundary_conditions(VectorF const & x_ini, VectorF const & x_end, VectorPar const & /*p*/) const
    {return this->boundary_conditions(x_ini, x_end);}

    /**
    * Evaluate the Jacobian of the boundary conditions with respect to \f$ [\mathbf{x}_0;
    * \mathbf{x}_f; \mathbf{p}] \f$ (default: boundary_conditions_jacobian() without parameters, finite
    * differences otherwise).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \return The Jacobian (size \f$ n_b \times (2N+N_p) \f$).
    */
    virtual MatrixX parametric_boundary_conditions_jacobian(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const
    {
      if constexpr (NP == 0) {return this->boundary_conditions_jacobian(x_ini, x_end);}
      else {
        return finite_differences_jacobian<Real, Eigen::Dynamic, 2*N+NP>([this] (VectorBP const & w)
          {return this->parametric_boundary_conditions(boundary_ini(w), boundary_end(w), parameters(w));},
          join_boundary(x_ini, x_end, p), this->boundary_conditions_number());
      }
    }

    /**
    * Evaluate the Hessian of the weighted boundary conditions \f$ \boldsymbol{\lambda}^\top\mathbf{b} \f$
    * with respect to \f$ [\mathbf{x}_0; \mathbf{x}_f; \mathbf{p}] \f$ (default:
    * boundary_conditions_hessian() without parameters, finite differences otherwise).
    * \param[in] x_ini Initial states \f$ \mathbf{x}_0 \f$.
    * \param[in] x_end Final states \f$ \mathbf{x}_f \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_b \f$).
    * \return The (symmetric) Hessian (size \f$ (2N+N_p) \times (2N+N_p) \f$).
    */
    virtual MatrixBP parametric_boundary_conditions_hessian(VectorF const & x_ini, VectorF const & x_end,
      VectorPar const & p, VectorX const & lambda) const
    {
      if constexpr (NP == 0) {return this->boundary_conditions_hessian(x_ini, x_end, lambda);}
      else {
        return finite_differences_hessian<Real, 2*N+NP>([this, &lambda] (VectorBP const & w)
          {return VectorBP(this->parametric_boundary_conditions_jacobian(boundary_ini(w), boundary_end(w),
            parameters(w)).transpose()*lambda);}, join_boundary(x_ini, x_end, p));
      }
    }

    /**
    * Evaluate the path constraints \f$ \mathbf{g}(\mathbf{x}, \mathbf{u}, \mathbf{p}, t) \f$ (default:
    * path_constraints()). Their number and bounds are those of path_constraints_number() and of the
    * bounds functions (at the nodes and at the stage points).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The path constraints value.
    */
    virtual VectorX parametric_path_constraints(VectorF const & x, VectorU const & u, VectorPar const & /*p*/, Real const t) const
    {return this->path_constraints(x, u, t);}

    /**
    * Evaluate the Jacobian of the path constraints with respect to \f$ [\mathbf{x}; \mathbf{u};
    * \mathbf{p}] \f$ (default: path_constraints_jacobian() without parameters, finite differences
    * otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Jacobian (size \f$ n_g \times (N+U+N_p) \f$).
    */
    virtual MatrixX parametric_path_constraints_jacobian(VectorF const & x, VectorU const & u, VectorPar const & p, Real const t) const
    {
      if constexpr (NP == 0) {return this->path_constraints_jacobian(x, u, t);}
      else {
        return finite_differences_jacobian<Real, Eigen::Dynamic, N+U+NP>([this, t] (VectorPP const & w)
          {return this->parametric_path_constraints(path_state(w), path_control(w), parameters(w), t);},
          join_path(x, u, p), this->path_constraints_number());
      }
    }

    /**
    * Evaluate the Hessian of the weighted path constraints \f$ \boldsymbol{\lambda}^\top\mathbf{g} \f$
    * with respect to \f$ [\mathbf{x}; \mathbf{u}; \mathbf{p}] \f$ (default: path_constraints_hessian()
    * without parameters, finite differences otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] u Controls \f$ \mathbf{u} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_g \f$).
    * \return The (symmetric) Hessian (size \f$ (N+U+N_p) \times (N+U+N_p) \f$).
    */
    virtual MatrixPP parametric_path_constraints_hessian(VectorF const & x, VectorU const & u, VectorPar const & p,
      Real const t, VectorX const & lambda) const
    {
      if constexpr (NP == 0) {return this->path_constraints_hessian(x, u, t, lambda);}
      else {
        return finite_differences_hessian<Real, N+U+NP>([this, t, &lambda] (VectorPP const & w)
          {return VectorPP(this->parametric_path_constraints_jacobian(path_state(w), path_control(w),
            parameters(w), t).transpose()*lambda);}, join_path(x, u, p));
      }
    }

    /**
    * Evaluate the pure state constraints \f$ \mathbf{q}(\mathbf{x}, \mathbf{p}, t) \f$ (default:
    * state_constraints()). Their number and bounds are those of state_constraints_number(),
    * state_constraints_lower() and state_constraints_upper().
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The pure state constraints value.
    */
    virtual VectorX parametric_state_constraints(VectorF const & x, VectorPar const & /*p*/, Real const t) const
    {return this->state_constraints(x, t);}

    /**
    * Evaluate the Jacobian of the pure state constraints with respect to \f$ [\mathbf{x}; \mathbf{p}]
    * \f$ (default: state_constraints_jacobian() without parameters, finite differences otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \return The Jacobian (size \f$ n_q \times (N+N_p) \f$).
    */
    virtual MatrixX parametric_state_constraints_jacobian(VectorF const & x, VectorPar const & p, Real const t) const
    {
      if constexpr (NP == 0) {return this->state_constraints_jacobian(x, t);}
      else {
        return finite_differences_jacobian<Real, Eigen::Dynamic, N+NP>([this, t] (VectorQP const & w)
          {return this->parametric_state_constraints(w.template head<N>(), parameters(w), t);},
          join_state(x, p), this->state_constraints_number());
      }
    }

    /**
    * Evaluate the Hessian of the weighted pure state constraints \f$ \boldsymbol{\lambda}^\top
    * \mathbf{q} \f$ with respect to \f$ [\mathbf{x}; \mathbf{p}] \f$ (default:
    * state_constraints_hessian() without parameters, finite differences otherwise).
    * \param[in] x States \f$ \mathbf{x} \f$.
    * \param[in] p Parameters \f$ \mathbf{p} \f$.
    * \param[in] t Independent variable (or time) \f$ t \f$.
    * \param[in] lambda Multipliers \f$ \boldsymbol{\lambda} \f$ (size \f$ n_q \f$).
    * \return The (symmetric) Hessian (size \f$ (N+N_p) \times (N+N_p) \f$).
    */
    virtual MatrixQP parametric_state_constraints_hessian(VectorF const & x, VectorPar const & p, Real const t,
      VectorX const & lambda) const
    {
      if constexpr (NP == 0) {return this->state_constraints_hessian(x, t, lambda);}
      else {
        return finite_differences_hessian<Real, N+NP>([this, t, &lambda] (VectorQP const & w)
          {return VectorQP(this->parametric_state_constraints_jacobian(w.template head<N>(), parameters(w),
            t).transpose()*lambda);}, join_state(x, p));
      }
    }

    /*\
     |  Structural sparsity patterns (default dense)
    \*/

    using MatrixXb = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic>; /**< Boolean pattern type. */

    // The patterns are in the arguments of the parametric functions, i.e., extended by the parameters
    // (appended last, so that without parameters they are those of the functions without them).

    /**
    * \return The structural pattern of the Jacobian of the DAE residual in its arguments
    * \f$ (\mathbf{x}, \mathbf{x}^{\prime}, \mathbf{u}, \mathbf{p}) \f$ (\f$ N \times (2N+U+N_p) \f$, true
    * where an entry may be nonzero). The transcriptions only store and compute the entries in the
    * patterns.
    */
    virtual MatrixXb dae_jacobian_pattern() const {return MatrixXb::Constant(N, 2*N+U+NP, true);}

    /** \return The structural pattern of the Hessian of any weighted sum of the DAE residuals in \f$ (\mathbf{x}, \mathbf{x}^{\prime}, \mathbf{u}, \mathbf{p}) \f$. */
    virtual MatrixXb dae_hessian_pattern() const {return MatrixXb::Constant(2*N+U+NP, 2*N+U+NP, true);}

    /** \return The structural pattern of the Hessian of the Lagrange term in \f$ (\mathbf{x}, \mathbf{u}, \mathbf{p}) \f$. */
    virtual MatrixXb lagrange_hessian_pattern() const {return MatrixXb::Constant(N+U+NP, N+U+NP, true);}

    /** \return The structural pattern of the Jacobian of the path constraints in \f$ (\mathbf{x}, \mathbf{u}, \mathbf{p}) \f$. */
    virtual MatrixXb path_jacobian_pattern() const {return MatrixXb::Constant(this->path_constraints_number(), N+U+NP, true);}

    /** \return The structural pattern of the Hessian of any weighted sum of the path constraints in \f$ (\mathbf{x}, \mathbf{u}, \mathbf{p}) \f$. */
    virtual MatrixXb path_hessian_pattern() const {return MatrixXb::Constant(N+U+NP, N+U+NP, true);}

    /** \return The structural pattern of the Jacobian of the pure state constraints in \f$ (\mathbf{x}, \mathbf{p}) \f$ (\f$ n_q \times (N+N_p) \f$). */
    virtual MatrixXb state_jacobian_pattern() const {return MatrixXb::Constant(this->state_constraints_number(), N+NP, true);}

    /** \return The structural pattern of the Hessian of any weighted sum of the pure state constraints in \f$ (\mathbf{x}, \mathbf{p}) \f$. */
    virtual MatrixXb state_hessian_pattern() const {return MatrixXb::Constant(N+NP, N+NP, true);}

    /** \return The structural pattern of the Jacobian of the invariants in \f$ \mathbf{x} \f$ (\f$ M \times N \f$). */
    virtual MatrixXb invariants_jacobian_pattern() const {return MatrixXb::Constant(M, N, true);}

    /** \return The structural pattern of the second (and contracted third) derivatives of the invariants in \f$ \mathbf{x} \f$. */
    virtual MatrixXb invariants_hessian_pattern() const {return MatrixXb::Constant(N, N, true);}

    /** \return The structural pattern of the Jacobian of the boundary conditions in \f$ (\mathbf{x}_0, \mathbf{x}_f, \mathbf{p}) \f$ (\f$ N_b \times (2N+N_p) \f$). */
    virtual MatrixXb boundary_jacobian_pattern() const {return MatrixXb::Constant(this->boundary_conditions_number(), 2*N+NP, true);}

    /** \return The structural pattern of the Hessian of the Mayer term plus any weighted sum of the boundary conditions in \f$ (\mathbf{x}_0, \mathbf{x}_f, \mathbf{p}) \f$. */
    virtual MatrixXb boundary_hessian_pattern() const {return MatrixXb::Constant(2*N+NP, 2*N+NP, true);}

  }; // class OptimalControlProblem

} // namespace Sandals

#endif // SANDALS_OPTIMAL_CONTROL_HH

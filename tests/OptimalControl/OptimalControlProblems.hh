/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Sandals project is distributed under the BSD 2-Clause License.                            *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef TESTS_OPTIMAL_CONTROL_PROBLEMS_HH
#define TESTS_OPTIMAL_CONTROL_PROBLEMS_HH

#include "Sandals.hh"
#include "Sandals/System/Controlled.hh"
#include "Sandals/OptimalControl.hh"

// Optimal control test problems. All derivatives are exact, except where stated otherwise (to
// exercise the finite differences defaults). Exact derivatives are required to converge IPOPT to
// tight tolerances (1e-12).
namespace TestOCP
{
  using namespace Sandals;
  using Real = double;

  static constexpr Real INFTY{std::numeric_limits<Real>::infinity()};

  /*\
   |  __     __          ____            ____       _
   |  \ \   / /_ _ _ __ |  _ \  ___ _ __|  _ \ ___ | |
   |   \ \ / / _` | '_ \| | | |/ _ \ '__| |_) / _ \| |
   |    \ V / (_| | | | | |_| |  __/ |  |  __/ (_) | |
   |     \_/ \__,_|_| |_|____/ \___|_|  |_|   \___/|_|
   |
  \*/

  // Van der Pol oscillator with additive control:
  //   x0' = x1
  //   x1' = (1 - x0^2) x1 - x0 + u
  class VanDerPol : public ControlledExplicit<Real, 2, 1>
  {
  public:
    VanDerPol() : ControlledExplicit<Real, 2, 1>("VanDerPol") {}

    VectorF f(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      VectorF f;
      f(0) = x(1);
      f(1) = (1.0 - x(0)*x(0))*x(1) - x(0) + u(0);
      return f;
    }

    MatrixJF Jf_x(VectorF const & x, VectorU const & /*u*/, Real /*t*/) const override
    {
      MatrixJF J;
      J(0, 0) = 0.0;                     J(0, 1) = 1.0;
      J(1, 0) = -2.0*x(0)*x(1) - 1.0;    J(1, 1) = 1.0 - x(0)*x(0);
      return J;
    }

    MatrixJU Jf_u(VectorF const & /*x*/, VectorU const & /*u*/, Real /*t*/) const override
    {
      MatrixJU J;
      J(0, 0) = 0.0;
      J(1, 0) = 1.0;
      return J;
    }

    // Only f1 is nonlinear: d2 f1/dx0^2 = -2 x1, d2 f1/dx0 dx1 = -2 x0.
    MatrixJF Hf_x_x(VectorF const & x, VectorU const & /*u*/, Real /*t*/, VectorF const & lambda) const override
    {
      MatrixJF H;
      H(0, 0) = -2.0*lambda(1)*x(1);    H(0, 1) = -2.0*lambda(1)*x(0);
      H(1, 0) = -2.0*lambda(1)*x(0);    H(1, 1) = 0.0;
      return H;
    }

    MatrixJU Hf_x_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixJU::Zero();}
    MatrixUU Hf_u_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixUU::Zero();}
  };

  // min  10 |x(T)|^2 + int_0^T (x0^2 + x1^2 + u^2) dt
  // s.t. x(0) = (1, 0), x1^2 + u^2 <= 4, |u| <= 1.5
  class VanDerPolOCP : public OptimalControlProblem<Real, 2, 1>
  {
  public:
    VanDerPolOCP(Real const T = 5.0)
      : OptimalControlProblem<Real, 2, 1>("VanDerPolOCP", std::make_shared<VanDerPol>(), 0.0, T)
    {
      this->u_bounds(VectorU(-1.5), VectorU(1.5));
    }

    // Mayer term on [x_ini; x_end]
    Real mayer(VectorF const & /*x_ini*/, VectorF const & x_end) const override
    {
      return 10.0*x_end.squaredNorm();
    }

    VectorB mayer_gradient(VectorF const & /*x_ini*/, VectorF const & x_end) const override
    {
      VectorB gradient(VectorB::Zero());
      gradient.tail<2>() = 20.0*x_end;
      return gradient;
    }

    MatrixB mayer_hessian(VectorF const & /*x_ini*/, VectorF const & /*x_end*/) const override
    {
      MatrixB hessian(MatrixB::Zero());
      hessian(2, 2) = 20.0;
      hessian(3, 3) = 20.0;
      return hessian;
    }

    // Lagrange term on [x; u]
    Real lagrange(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return x.squaredNorm() + u.squaredNorm();
    }

    VectorP lagrange_gradient(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      VectorP gradient;
      gradient << 2.0*x, 2.0*u;
      return gradient;
    }

    MatrixP lagrange_hessian(VectorF const & /*x*/, VectorU const & /*u*/, Real /*t*/) const override
    {
      return 2.0*MatrixP::Identity();
    }

    // Boundary conditions x(0) = (1, 0)
    Integer boundary_conditions_number() const override {return 2;}

    VectorX boundary_conditions(VectorF const & x_ini, VectorF const & /*x_end*/) const override
    {
      return x_ini - VectorF(1.0, 0.0);
    }

    MatrixX boundary_conditions_jacobian(VectorF const & /*x_ini*/, VectorF const & /*x_end*/) const override
    {
      MatrixX jacobian(MatrixX::Zero(2, 4));
      jacobian(0, 0) = 1.0;
      jacobian(1, 1) = 1.0;
      return jacobian;
    }

    MatrixB boundary_conditions_hessian(VectorF const &, VectorF const &, VectorX const &) const override
    {
      return MatrixB::Zero();
    }

    // Path constraint x1^2 + u^2 <= 4
    Integer path_constraints_number() const override {return 1;}

    VectorX path_constraints(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorX::Constant(1, x(1)*x(1) + u(0)*u(0));
    }

    VectorX path_constraints_upper() const override {return VectorX::Constant(1, 4.0);}

    MatrixX path_constraints_jacobian(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      MatrixX jacobian(1, 3);
      jacobian << 0.0, 2.0*x(1), 2.0*u(0);
      return jacobian;
    }

    MatrixP path_constraints_hessian(VectorF const &, VectorU const &, Real, VectorX const & lambda) const override
    {
      MatrixP hessian(MatrixP::Zero());
      hessian(1, 1) = 2.0*lambda(0);
      hessian(2, 2) = 2.0*lambda(0);
      return hessian;
    }
  };

  // Same problem, defined by the functions values only: every derivative of the problem uses the
  // finite differences defaults (the control bounds are left to the caller).
  class VanDerPolOCPValuesOnly : public OptimalControlProblem<Real, 2, 1>
  {
  public:
    VanDerPolOCPValuesOnly(Real const T = 5.0)
      : OptimalControlProblem<Real, 2, 1>("VanDerPolOCPValuesOnly", std::make_shared<VanDerPol>(), 0.0, T)
    {}

    Real mayer(VectorF const & /*x_ini*/, VectorF const & x_end) const override
    {
      return 10.0*x_end.squaredNorm();
    }

    Real lagrange(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return x.squaredNorm() + u.squaredNorm();
    }

    Integer boundary_conditions_number() const override {return 2;}

    VectorX boundary_conditions(VectorF const & x_ini, VectorF const & /*x_end*/) const override
    {
      return x_ini - VectorF(1.0, 0.0);
    }

    Integer path_constraints_number() const override {return 1;}

    VectorX path_constraints(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorX::Constant(1, x(1)*x(1) + u(0)*u(0));
    }

    VectorX path_constraints_upper() const override {return VectorX::Constant(1, 4.0);}
  };

  /*\
   |   ___           _                _   ____    _    _____
   |  |_ _|_ __   __| | _____  __    / | |  _ \  / \  | ____|
   |   | || '_ \ / _` |/ _ \ \/ /____| | | | | |/ _ \ |  _|
   |   | || | | | (_| |  __/>  <_____| | | |_| / ___ \| |___
   |  |___|_| |_|\__,_|\___/_/\_\    |_| |____/_/   \_\_____|
   |
  \*/

  // Index-1 DAE with differential state x and algebraic state z:
  //   x' = -x + z + u
  //   0  = z - x^2
  // The Hessians are left to the finite differences defaults on purpose.
  class SemiLinearDAE : public Controlled<Real, 2, 1>
  {
  public:
    SemiLinearDAE() : Controlled<Real, 2, 1>("SemiLinearDAE") {}

    VectorF F(VectorF const & x, VectorF const & x_dot, VectorU const & u, Real /*t*/) const override
    {
      Real const state{x(0)}, algebraic{x(1)};
      VectorF F;
      F(0) = x_dot(0) + state - algebraic - u(0);
      F(1) = algebraic - state*state;
      return F;
    }

    MatrixJF JF_x(VectorF const & x, VectorF const & /*x_dot*/, VectorU const & /*u*/, Real /*t*/) const override
    {
      MatrixJF J;
      J(0, 0) = 1.0;          J(0, 1) = -1.0;
      J(1, 0) = -2.0*x(0);    J(1, 1) = 1.0;
      return J;
    }

    MatrixJF JF_x_dot(VectorF const &, VectorF const &, VectorU const &, Real) const override
    {
      MatrixJF J(MatrixJF::Zero());
      J(0, 0) = 1.0; // the algebraic state has no derivative
      return J;
    }

    MatrixJU JF_u(VectorF const &, VectorF const &, VectorU const &, Real) const override
    {
      MatrixJU J;
      J(0, 0) = -1.0;
      J(1, 0) = 0.0;
      return J;
    }
  };

  // min  int_0^T (x^2 + u^2) dt
  // s.t. x(0) = x0, z(0) = x(0)^2
  // The initial conditions must be consistent: the algebraic state is fixed by z(0) = x(0)^2,
  // otherwise z(0) is a free direction of the NLP.
  class SemiLinearDAEOCP : public OptimalControlProblem<Real, 2, 1>
  {
    Real m_x0;

  public:
    SemiLinearDAEOCP(Real const x0 = 0.5, Real const T = 2.0)
      : OptimalControlProblem<Real, 2, 1>("SemiLinearDAEOCP", std::make_shared<SemiLinearDAE>(), 0.0, T),
        m_x0(x0)
    {}

    Real lagrange(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return x(0)*x(0) + u(0)*u(0);
    }

    VectorP lagrange_gradient(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorP(2.0*x(0), 0.0, 2.0*u(0));
    }

    MatrixP lagrange_hessian(VectorF const &, VectorU const &, Real) const override
    {
      MatrixP hessian(MatrixP::Zero());
      hessian(0, 0) = 2.0;
      hessian(2, 2) = 2.0;
      return hessian;
    }

    Integer boundary_conditions_number() const override {return 2;}

    VectorX boundary_conditions(VectorF const & x_ini, VectorF const & /*x_end*/) const override
    {
      VectorX b(2);
      b(0) = x_ini(0) - this->m_x0;
      b(1) = x_ini(1) - x_ini(0)*x_ini(0);
      return b;
    }

    MatrixX boundary_conditions_jacobian(VectorF const & x_ini, VectorF const & /*x_end*/) const override
    {
      MatrixX jacobian(MatrixX::Zero(2, 4));
      jacobian(0, 0) = 1.0;
      jacobian(1, 0) = -2.0*x_ini(0);
      jacobian(1, 1) = 1.0;
      return jacobian;
    }

    MatrixB boundary_conditions_hessian(VectorF const &, VectorF const &, VectorX const & lambda) const override
    {
      MatrixB hessian(MatrixB::Zero());
      hessian(0, 0) = -2.0*lambda(1);
      return hessian;
    }
  };

  // Equivalent ODE, obtained by eliminating z = x^2:
  //   x' = -x + x^2 + u
  class SemiLinearODE : public ControlledExplicit<Real, 1, 1>
  {
  public:
    SemiLinearODE() : ControlledExplicit<Real, 1, 1>("SemiLinearODE") {}

    VectorF f(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorF(-x(0) + x(0)*x(0) + u(0));
    }

    MatrixJF Jf_x(VectorF const & x, VectorU const & /*u*/, Real /*t*/) const override
    {
      return MatrixJF(-1.0 + 2.0*x(0));
    }

    MatrixJU Jf_u(VectorF const &, VectorU const &, Real) const override {return MatrixJU(1.0);}

    MatrixJF Hf_x_x(VectorF const &, VectorU const &, Real, VectorF const & lambda) const override
    {
      return MatrixJF(2.0*lambda(0));
    }

    MatrixJU Hf_x_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixJU::Zero();}
    MatrixUU Hf_u_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixUU::Zero();}
  };

  class SemiLinearODEOCP : public OptimalControlProblem<Real, 1, 1>
  {
    Real m_x0;

  public:
    SemiLinearODEOCP(Real const x0 = 0.5, Real const T = 2.0)
      : OptimalControlProblem<Real, 1, 1>("SemiLinearODEOCP", std::make_shared<SemiLinearODE>(), 0.0, T),
        m_x0(x0)
    {}

    Real lagrange(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return x(0)*x(0) + u(0)*u(0);
    }

    VectorP lagrange_gradient(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorP(2.0*x(0), 2.0*u(0));
    }

    MatrixP lagrange_hessian(VectorF const &, VectorU const &, Real) const override
    {
      return 2.0*MatrixP::Identity();
    }

    Integer boundary_conditions_number() const override {return 1;}

    VectorX boundary_conditions(VectorF const & x_ini, VectorF const & /*x_end*/) const override
    {
      return VectorX::Constant(1, x_ini(0) - this->m_x0);
    }

    MatrixX boundary_conditions_jacobian(VectorF const &, VectorF const &) const override
    {
      MatrixX jacobian(MatrixX::Zero(1, 2));
      jacobian(0, 0) = 1.0;
      return jacobian;
    }

    MatrixB boundary_conditions_hessian(VectorF const &, VectorF const &, VectorX const &) const override
    {
      return MatrixB::Zero();
    }
  };

  /*\
   |   ____              _     _        ___       _                       _
   |  |  _ \  ___  _   _| |__ | | ___  |_ _|_ __ | |_ ___  __ _ _ __ __ _| |_ ___  _ __
   |  | | | |/ _ \| | | | '_ \| |/ _ \  | || '_ \| __/ _ \/ _` | '__/ _` | __/ _ \| '__|
   |  | |_| | (_) | |_| | |_) | |  __/  | || | | | ||  __/ (_| | | | (_| | || (_) | |
   |  |____/ \___/ \__,_|_.__/|_|\___| |___|_| |_|\__\___|\__, |_|  \__,_|\__\___/|_|
   |                                                      |___/
  \*/

  // Double integrator:
  //   x0' = x1
  //   x1' = u
  class DoubleIntegrator : public ControlledExplicit<Real, 2, 1>
  {
  public:
    DoubleIntegrator() : ControlledExplicit<Real, 2, 1>("DoubleIntegrator") {}

    VectorF f(VectorF const & x, VectorU const & u, Real /*t*/) const override
    {
      return VectorF(x(1), u(0));
    }

    MatrixJF Jf_x(VectorF const &, VectorU const &, Real) const override
    {
      MatrixJF J(MatrixJF::Zero());
      J(0, 1) = 1.0;
      return J;
    }

    MatrixJU Jf_u(VectorF const &, VectorU const &, Real) const override
    {
      MatrixJU J;
      J(0, 0) = 0.0;
      J(1, 0) = 1.0;
      return J;
    }

    MatrixJF Hf_x_x(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixJF::Zero();}
    MatrixJU Hf_x_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixJU::Zero();}
    MatrixUU Hf_u_u(VectorF const &, VectorU const &, Real, VectorF const &) const override {return MatrixUU::Zero();}
  };

  // min  int_0^1 u^2/2 dt,  s.t. x(0) = x_ini, x(1) = x_end
  //  - rest-to-rest x(0) = (0, 0), x(1) = (1, 0): optimal u = 6 - 12 t, J* = 6;
  //  - Bryson-Denham x(0) = (0, 1), x(1) = (0, -1) with x0 <= 1/9: J* = 4.
  class DoubleIntegratorOCP : public OptimalControlProblem<Real, 2, 1>
  {
    VectorF m_x_ini;
    VectorF m_x_end;

  public:
    DoubleIntegratorOCP(VectorF const & x_ini, VectorF const & x_end)
      : OptimalControlProblem<Real, 2, 1>("DoubleIntegratorOCP", std::make_shared<DoubleIntegrator>(), 0.0, 1.0),
        m_x_ini(x_ini), m_x_end(x_end)
    {}

    Real lagrange(VectorF const &, VectorU const & u, Real) const override
    {
      return 0.5*u(0)*u(0);
    }

    VectorP lagrange_gradient(VectorF const &, VectorU const & u, Real) const override
    {
      return VectorP(0.0, 0.0, u(0));
    }

    MatrixP lagrange_hessian(VectorF const &, VectorU const &, Real) const override
    {
      MatrixP hessian(MatrixP::Zero());
      hessian(2, 2) = 1.0;
      return hessian;
    }

    Integer boundary_conditions_number() const override {return 4;}

    VectorX boundary_conditions(VectorF const & x_ini, VectorF const & x_end) const override
    {
      VectorX b(4);
      b << x_ini - this->m_x_ini, x_end - this->m_x_end;
      return b;
    }

    MatrixX boundary_conditions_jacobian(VectorF const &, VectorF const &) const override
    {
      return MatrixX::Identity(4, 4);
    }

    MatrixB boundary_conditions_hessian(VectorF const &, VectorF const &, VectorX const &) const override
    {
      return MatrixB::Zero();
    }
  };

  /*\
   |   ____                                _
   |  |  _ \ __ _ _ __ __ _ _ __ ___   ___| |_ ___ _ __ ___
   |  | |_) / _` | '__/ _` | '_ ` _ \ / _ \ __/ _ \ '__/ __|
   |  |  __/ (_| | | | (_| | | | | | |  __/ ||  __/ |  \__ \
   |  |_|   \__,_|_|  \__,_|_| |_| |_|\___|\__\___|_|  |___/
   |
  \*/

  // A problem with two static parameters p = (p0, p1) built on a problem without them (N >= 2), with
  // exact derivatives from those of the base problem. The parameters enter every term:
  //   F(x, x', u + c(p) 1, t),  c(p) = p0 + p0 p1  (a shift of all the controls),
  //   L + p0^2 x0 u0 + p1 x1,   phi + p0 p1 + p1^2 x_f0,   b + p1 x_f0 e_0 (first row only),
  //   g + p0 x0 u0 (every row), q + p1 x0^2 (every row).
  // The invariants are those of the base system. The structural patterns are those of the base
  // problem extended by the entries of the parameters, so that the sparse transcription is exercised
  // with structurally zero columns of the parameters (e.g., p1 in g).
  template <Integer N, Integer U, Integer M>
  class ParametricOCP : public OptimalControlProblem<Real, N, U, M, 2>
  {
  public:
    static constexpr Integer NP{2};
    using Base    = OptimalControlProblem<Real, N, U, M, NP>;
    using BaseOCP = OptimalControlProblem<Real, N, U, M>;
    using typename Base::VectorF;
    using typename Base::VectorU;
    using typename Base::VectorPar;
    using typename Base::VectorBP;
    using typename Base::MatrixBP;
    using typename Base::VectorPP;
    using typename Base::MatrixPP;
    using typename Base::MatrixQP;
    using typename Base::MatrixJW;
    using typename Base::MatrixW;
    using typename Base::VectorX;
    using typename Base::MatrixX;
    using typename Base::MatrixXb;
    static_assert(N >= 2, "ParametricOCP: at least two states.");

  private:
    std::shared_ptr<BaseOCP> m_base;
    static constexpr Integer W{2*N + U}; // DAE arguments of the base problem
    static Eigen::Vector<Real, 0> none() {return Eigen::Vector<Real, 0>();}
    static Real c(VectorPar const & p) {return p(0) + p(0)*p(1);}
    static Eigen::Vector2d c_p(VectorPar const & p) {return Eigen::Vector2d(1.0 + p(1), p(0));}
    static VectorU shifted(VectorU const & u, VectorPar const & p) {return u + VectorU::Constant(c(p));}

  public:
    explicit ParametricOCP(std::shared_ptr<BaseOCP> t_base)
      : Base("Parametric" + t_base->name(), t_base->system(), t_base->t_ini(), t_base->t_end()), m_base(t_base)
    {
      this->x_bounds(t_base->x_lower(), t_base->x_upper());
      this->u_bounds(t_base->u_lower(), t_base->u_upper());
    }

    // Numbers and bounds of the base problem
    Integer boundary_conditions_number() const override {return this->m_base->boundary_conditions_number();}
    VectorX boundary_conditions_lower() const override {return this->m_base->boundary_conditions_lower();}
    VectorX boundary_conditions_upper() const override {return this->m_base->boundary_conditions_upper();}
    Integer path_constraints_number() const override {return this->m_base->path_constraints_number();}
    VectorX path_constraints_lower() const override {return this->m_base->path_constraints_lower();}
    VectorX path_constraints_upper() const override {return this->m_base->path_constraints_upper();}
    VectorX stage_path_constraints_lower() const override {return this->m_base->stage_path_constraints_lower();}
    VectorX stage_path_constraints_upper() const override {return this->m_base->stage_path_constraints_upper();}
    Integer state_constraints_number() const override {return this->m_base->state_constraints_number();}
    VectorX state_constraints_lower() const override {return this->m_base->state_constraints_lower();}
    VectorX state_constraints_upper() const override {return this->m_base->state_constraints_upper();}

    // Dynamics: the base one with the shifted controls
    VectorF parametric_dae(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p, Real t) const override
    {return this->m_base->parametric_dae(x, x_dot, shifted(u, p), none(), t);}

    MatrixJW parametric_dae_jacobian(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p, Real t) const override
    {
      MatrixJW J;
      J.template leftCols<W>() = this->m_base->parametric_dae_jacobian(x, x_dot, shifted(u, p), none(), t);
      J.template rightCols<NP>() = J.template middleCols<U>(2*N).rowwise().sum() * c_p(p).transpose();
      return J;
    }

    MatrixW parametric_dae_hessian(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p, Real t,
      VectorF const & lambda) const override
    {
      Eigen::Matrix<Real, W, W> const H{this->m_base->parametric_dae_hessian(x, x_dot, shifted(u, p), none(), t, lambda)};
      Eigen::Vector<Real, W> const s{H.template rightCols<U>().rowwise().sum()}; // derivative of the gradient in c
      Real const dc{lambda.dot(this->m_base->parametric_dae_jacobian(x, x_dot, shifted(u, p), none(), t).template middleCols<U>(2*N).rowwise().sum())};
      MatrixW Hp(MatrixW::Zero());
      Hp.template topLeftCorner<W, W>() = H;
      Hp.template topRightCorner<W, NP>() = s * c_p(p).transpose();
      Hp.template bottomLeftCorner<NP, W>() = c_p(p) * s.transpose();
      Hp.template bottomRightCorner<NP, NP>() = s.template tail<U>().sum() * c_p(p) * c_p(p).transpose();
      Hp(W, W + 1) += dc; // second derivative of c(p)
      Hp(W + 1, W) += dc;
      return Hp;
    }

    // Mayer term
    Real parametric_mayer(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {return this->m_base->mayer(x_ini, x_end) + p(0)*p(1) + p(1)*p(1)*x_end(0);}

    VectorBP parametric_mayer_gradient(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {
      VectorBP g;
      g << this->m_base->mayer_gradient(x_ini, x_end), p(1), p(0) + 2.0*p(1)*x_end(0);
      g(N) += p(1)*p(1);
      return g;
    }

    MatrixBP parametric_mayer_hessian(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {
      MatrixBP H(MatrixBP::Zero());
      H.template topLeftCorner<2*N, 2*N>() = this->m_base->mayer_hessian(x_ini, x_end);
      H(2*N, 2*N + 1) = H(2*N + 1, 2*N) = 1.0;
      H(2*N + 1, 2*N + 1) = 2.0*x_end(0);
      H(N, 2*N + 1) = H(2*N + 1, N) = 2.0*p(1);
      return H;
    }

    // Lagrange term
    Real parametric_lagrange(VectorF const & x, VectorU const & u, VectorPar const & p, Real t) const override
    {return this->m_base->lagrange(x, u, t) + p(0)*p(0)*x(0)*u(0) + p(1)*x(1);}

    VectorPP parametric_lagrange_gradient(VectorF const & x, VectorU const & u, VectorPar const & p, Real t) const override
    {
      VectorPP g;
      g << this->m_base->lagrange_gradient(x, u, t), 2.0*p(0)*x(0)*u(0), x(1);
      g(0) += p(0)*p(0)*u(0);
      g(1) += p(1);
      g(N) += p(0)*p(0)*x(0);
      return g;
    }

    MatrixPP parametric_lagrange_hessian(VectorF const & x, VectorU const & u, VectorPar const & p, Real t) const override
    {
      MatrixPP H(MatrixPP::Zero());
      H.template topLeftCorner<N + U, N + U>() = this->m_base->lagrange_hessian(x, u, t);
      Integer const P0{N + U}, P1{N + U + 1};
      H(0, N) += p(0)*p(0);       H(N, 0) += p(0)*p(0);
      H(0, P0) = 2.0*p(0)*u(0);   H(P0, 0) = H(0, P0);
      H(N, P0) = 2.0*p(0)*x(0);   H(P0, N) = H(N, P0);
      H(P0, P0) = 2.0*x(0)*u(0);
      H(1, P1) = H(P1, 1) = 1.0;
      return H;
    }

    // Boundary conditions: the first row plus p1 x_f0
    VectorX parametric_boundary_conditions(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {
      VectorX b{this->m_base->boundary_conditions(x_ini, x_end)};
      if (b.size() > 0) {b(0) += p(1)*x_end(0);}
      return b;
    }

    MatrixX parametric_boundary_conditions_jacobian(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {
      Integer const nb{this->boundary_conditions_number()};
      MatrixX J(MatrixX::Zero(nb, 2*N + NP));
      if (nb == 0) {return J;}
      J.leftCols(2*N) = this->m_base->boundary_conditions_jacobian(x_ini, x_end);
      J(0, N) += p(1);
      J(0, 2*N + 1) = x_end(0);
      return J;
    }

    MatrixBP parametric_boundary_conditions_hessian(VectorF const & x_ini, VectorF const & x_end, VectorPar const &,
      VectorX const & lambda) const override
    {
      MatrixBP H(MatrixBP::Zero());
      if (lambda.size() == 0) {return H;}
      H.template topLeftCorner<2*N, 2*N>() = this->m_base->boundary_conditions_hessian(x_ini, x_end, lambda);
      H(N, 2*N + 1) = H(2*N + 1, N) = lambda(0);
      return H;
    }

    // Path constraints: every row plus p0 x0 u0
    VectorX parametric_path_constraints(VectorF const & x, VectorU const & u, VectorPar const & p, Real t) const override
    {return this->m_base->path_constraints(x, u, t).array() + p(0)*x(0)*u(0);}

    MatrixX parametric_path_constraints_jacobian(VectorF const & x, VectorU const & u, VectorPar const & p, Real t) const override
    {
      Integer const ng{this->path_constraints_number()};
      MatrixX J(MatrixX::Zero(ng, N + U + NP));
      J.leftCols(N + U) = this->m_base->path_constraints_jacobian(x, u, t);
      J.col(0).array() += p(0)*u(0);
      J.col(N).array() += p(0)*x(0);
      J.col(N + U).setConstant(x(0)*u(0));
      return J;
    }

    MatrixPP parametric_path_constraints_hessian(VectorF const & x, VectorU const & u, VectorPar const & p, Real t,
      VectorX const & lambda) const override
    {
      MatrixPP H(MatrixPP::Zero());
      H.template topLeftCorner<N + U, N + U>() = this->m_base->path_constraints_hessian(x, u, t, lambda);
      Real const sum{lambda.sum()};
      H(0, N) += p(0)*sum;       H(N, 0) += p(0)*sum;
      H(0, N + U) = u(0)*sum;    H(N + U, 0) = H(0, N + U);
      H(N, N + U) = x(0)*sum;    H(N + U, N) = H(N, N + U);
      return H;
    }

    // Pure state constraints: every row plus p1 x0^2
    VectorX parametric_state_constraints(VectorF const & x, VectorPar const & p, Real t) const override
    {return this->m_base->state_constraints(x, t).array() + p(1)*x(0)*x(0);}

    MatrixX parametric_state_constraints_jacobian(VectorF const & x, VectorPar const & p, Real t) const override
    {
      Integer const nq{this->state_constraints_number()};
      MatrixX J(MatrixX::Zero(nq, N + NP));
      J.leftCols(N) = this->m_base->state_constraints_jacobian(x, t);
      J.col(0).array() += 2.0*p(1)*x(0);
      J.col(N + 1).setConstant(x(0)*x(0));
      return J;
    }

    MatrixQP parametric_state_constraints_hessian(VectorF const & x, VectorPar const & p, Real t, VectorX const & lambda) const override
    {
      MatrixQP H(MatrixQP::Zero());
      H.template topLeftCorner<N, N>() = this->m_base->state_constraints_hessian(x, t, lambda);
      Real const sum{lambda.sum()};
      H(0, 0) += 2.0*p(1)*sum;
      H(0, N + 1) = H(N + 1, 0) = 2.0*x(0)*sum;
      return H;
    }

    // Structural patterns: those of the base problem, extended by the entries of the parameters
    MatrixXb dae_jacobian_pattern() const override
    {
      MatrixXb const B{this->m_base->dae_jacobian_pattern()};
      MatrixXb P(N, W + NP);
      P << B, B.middleCols(2*N, U).rowwise().any().replicate(1, NP);
      return P;
    }
    MatrixXb dae_hessian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(W + NP, W + NP, true));
      P.topLeftCorner(W, W) = this->m_base->dae_hessian_pattern();
      return P;
    }
    MatrixXb lagrange_hessian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(N + U + NP, N + U + NP, false));
      P.topLeftCorner(N + U, N + U) = this->m_base->lagrange_hessian_pattern();
      Integer const P0{N + U}, P1{N + U + 1};
      P(0, N) = P(N, 0) = P(0, P0) = P(P0, 0) = P(N, P0) = P(P0, N) = P(P0, P0) = P(1, P1) = P(P1, 1) = true;
      return P;
    }
    MatrixXb path_jacobian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(this->path_constraints_number(), N + U + NP, false));
      P.leftCols(N + U) = this->m_base->path_jacobian_pattern();
      P.col(0).setConstant(true);
      P.col(N).setConstant(true);
      P.col(N + U).setConstant(true); // p1 does not enter g
      return P;
    }
    MatrixXb path_hessian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(N + U + NP, N + U + NP, false));
      P.topLeftCorner(N + U, N + U) = this->m_base->path_hessian_pattern();
      P(0, N) = P(N, 0) = P(0, N + U) = P(N + U, 0) = P(N, N + U) = P(N + U, N) = true;
      return P;
    }
    MatrixXb state_jacobian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(this->state_constraints_number(), N + NP, false));
      P.leftCols(N) = this->m_base->state_jacobian_pattern();
      P.col(0).setConstant(true);
      P.col(N + 1).setConstant(true); // p0 does not enter q
      return P;
    }
    MatrixXb state_hessian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(N + NP, N + NP, false));
      P.topLeftCorner(N, N) = this->m_base->state_hessian_pattern();
      P(0, 0) = P(0, N + 1) = P(N + 1, 0) = true;
      return P;
    }
    MatrixXb invariants_jacobian_pattern() const override {return this->m_base->invariants_jacobian_pattern();}
    MatrixXb invariants_hessian_pattern() const override {return this->m_base->invariants_hessian_pattern();}
    MatrixXb boundary_jacobian_pattern() const override
    {
      Integer const nb{this->boundary_conditions_number()};
      MatrixXb P(MatrixXb::Constant(nb, 2*N + NP, false));
      P.leftCols(2*N) = this->m_base->boundary_jacobian_pattern();
      if (nb > 0) {P(0, N) = P(0, 2*N + 1) = true;}
      return P;
    }
    MatrixXb boundary_hessian_pattern() const override
    {
      MatrixXb P(MatrixXb::Constant(2*N + NP, 2*N + NP, false));
      P.topLeftCorner(2*N, 2*N) = this->m_base->boundary_hessian_pattern();
      P(2*N, 2*N + 1) = P(2*N + 1, 2*N) = P(2*N + 1, 2*N + 1) = P(N, 2*N + 1) = P(2*N + 1, N) = true;
      return P;
    }
  };

  // Minimum-time rest-to-rest double integrator, with the final time T as the parameter p, by the time
  // scaling t = p tau on tau in [0, 1]:
  //   min p  s.t.  x0' = p x1,  x1' = p u,  |u| <= 1,  x(0) = (0, 0),  x(1) = (1, 0).
  // The solution is bang-bang, u = 1 on tau < 1/2 and u = -1 after, with T* = 2. The system (the
  // double integrator in the physical time, p = 1) is not used by the transcription, which evaluates
  // the dynamics by parametric_dae().
  class MinimumTimeOCP : public OptimalControlProblem<Real, 2, 1, 0, 1>
  {
  public:
    using Base = OptimalControlProblem<Real, 2, 1, 0, 1>;

    MinimumTimeOCP() : Base("MinimumTimeOCP", std::make_shared<DoubleIntegrator>(), 0.0, 1.0)
    {
      this->u_bounds(VectorU::Constant(-1.0), VectorU::Constant(1.0));
      this->p_bounds(VectorPar::Constant(0.5), VectorPar::Constant(10.0));
    }

    VectorF parametric_dae(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p, Real) const override
    {return VectorF(x_dot(0) - p(0)*x(1), x_dot(1) - p(0)*u(0));}

    MatrixJW parametric_dae_jacobian(VectorF const & x, VectorF const &, VectorU const & u, VectorPar const & p, Real) const override
    {
      MatrixJW J(MatrixJW::Zero()); // columns x0, x1, x0', x1', u, p
      J(0, 1) = -p(0); J(0, 2) = 1.0; J(0, 5) = -x(1);
      J(1, 3) = 1.0;   J(1, 4) = -p(0); J(1, 5) = -u(0);
      return J;
    }

    MatrixW parametric_dae_hessian(VectorF const &, VectorF const &, VectorU const &, VectorPar const &, Real,
      VectorF const & lambda) const override
    {
      MatrixW H(MatrixW::Zero());
      H(1, 5) = H(5, 1) = -lambda(0);
      H(4, 5) = H(5, 4) = -lambda(1);
      return H;
    }

    Real parametric_mayer(VectorF const &, VectorF const &, VectorPar const & p) const override {return p(0);}
    VectorBP parametric_mayer_gradient(VectorF const &, VectorF const &, VectorPar const &) const override {return VectorBP::Unit(4);}
    MatrixBP parametric_mayer_hessian(VectorF const &, VectorF const &, VectorPar const &) const override {return MatrixBP::Zero();}

    Integer boundary_conditions_number() const override {return 4;}
    VectorX parametric_boundary_conditions(VectorF const & x_ini, VectorF const & x_end, VectorPar const &) const override
    {return VectorX{{x_ini(0), x_ini(1), x_end(0) - 1.0, x_end(1)}};}
    MatrixX parametric_boundary_conditions_jacobian(VectorF const &, VectorF const &, VectorPar const &) const override
    {return MatrixX::Identity(4, 5);}
    MatrixBP parametric_boundary_conditions_hessian(VectorF const &, VectorF const &, VectorPar const &, VectorX const &) const override
    {return MatrixBP::Zero();}
  };

  // Minimum energy displacement with a drag coefficient p to be designed, with tau = t in [0, 1]:
  //   min W (p - 1)^2/2 + int u^2/2 + A p v dt
  //   s.t. s' = v,  v' = u - p v,  s(0) = v(0) = 0,  s(1) = D + B p,  v(1) = 0,
  //        g = u - p v + B p <= G_MAX  (the acceleration and a margin, a mixed constraint, at the
  //                                     stage points),
  //        q = v + B p <= V_MAX  (the speed, a pure state constraint of order one, at the nodes).
  // The parameter enters every term of the stationarity of the Lagrangian in p, and both constraints
  // are active: the acceleration at the start, the speed on a middle arc.
  class DragDesignOCP : public OptimalControlProblem<Real, 2, 1, 0, 1>
  {
  public:
    using Base = OptimalControlProblem<Real, 2, 1, 0, 1>;
    static constexpr Real W{10.0}, A{0.1}, B{0.1}, D{0.85}, G_MAX{4.0}, V_MAX{1.25};

    DragDesignOCP() : Base("DragDesignOCP", std::make_shared<DoubleIntegrator>(), 0.0, 1.0) {}

    // DAE, columns s, v, s', v', u, p
    VectorF parametric_dae(VectorF const & x, VectorF const & x_dot, VectorU const & u, VectorPar const & p, Real) const override
    {return VectorF(x_dot(0) - x(1), x_dot(1) - u(0) + p(0)*x(1));}

    MatrixJW parametric_dae_jacobian(VectorF const & x, VectorF const &, VectorU const &, VectorPar const & p, Real) const override
    {
      MatrixJW J(MatrixJW::Zero());
      J(0, 1) = -1.0; J(0, 2) = 1.0;
      J(1, 1) = p(0); J(1, 3) = 1.0; J(1, 4) = -1.0; J(1, 5) = x(1);
      return J;
    }

    MatrixW parametric_dae_hessian(VectorF const &, VectorF const &, VectorU const &, VectorPar const &, Real,
      VectorF const & lambda) const override
    {
      MatrixW H(MatrixW::Zero());
      H(1, 5) = H(5, 1) = lambda(1);
      return H;
    }

    // Mayer term W (p - 1)^2/2, columns s0, v0, s1, v1, p
    Real parametric_mayer(VectorF const &, VectorF const &, VectorPar const & p) const override {return 0.5*W*(p(0) - 1.0)*(p(0) - 1.0);}
    VectorBP parametric_mayer_gradient(VectorF const &, VectorF const &, VectorPar const & p) const override {return W*(p(0) - 1.0)*VectorBP::Unit(4);}
    MatrixBP parametric_mayer_hessian(VectorF const &, VectorF const &, VectorPar const &) const override
    {MatrixBP H(MatrixBP::Zero()); H(4, 4) = W; return H;}

    // Lagrange term u^2/2 + A p v, columns s, v, u, p
    Real parametric_lagrange(VectorF const & x, VectorU const & u, VectorPar const & p, Real) const override
    {return 0.5*u(0)*u(0) + A*p(0)*x(1);}
    VectorPP parametric_lagrange_gradient(VectorF const & x, VectorU const & u, VectorPar const & p, Real) const override
    {return VectorPP(0.0, A*p(0), u(0), A*x(1));}
    MatrixPP parametric_lagrange_hessian(VectorF const &, VectorU const &, VectorPar const &, Real) const override
    {
      MatrixPP H(MatrixPP::Zero());
      H(2, 2) = 1.0;
      H(1, 3) = H(3, 1) = A;
      return H;
    }

    Integer boundary_conditions_number() const override {return 4;}
    VectorX parametric_boundary_conditions(VectorF const & x_ini, VectorF const & x_end, VectorPar const & p) const override
    {return VectorX{{x_ini(0), x_ini(1), x_end(0) - D - B*p(0), x_end(1)}};}
    MatrixX parametric_boundary_conditions_jacobian(VectorF const &, VectorF const &, VectorPar const &) const override
    {
      MatrixX J(MatrixX::Identity(4, 5));
      J(2, 4) = -B;
      return J;
    }
    MatrixBP parametric_boundary_conditions_hessian(VectorF const &, VectorF const &, VectorPar const &, VectorX const &) const override
    {return MatrixBP::Zero();}

    // The acceleration, at the stage points only (infinite bounds at the nodes)
    Integer path_constraints_number() const override {return 1;}
    VectorX path_constraints_lower() const override {return VectorX::Constant(1, -INFTY);}
    VectorX path_constraints_upper() const override {return VectorX::Constant(1, INFTY);}
    VectorX stage_path_constraints_upper() const override {return VectorX::Constant(1, G_MAX);}
    VectorX parametric_path_constraints(VectorF const & x, VectorU const & u, VectorPar const & p, Real) const override
    {return VectorX::Constant(1, u(0) - p(0)*x(1) + B*p(0));}
    MatrixX parametric_path_constraints_jacobian(VectorF const & x, VectorU const &, VectorPar const & p, Real) const override
    {return MatrixX{{0.0, -p(0), 1.0, B - x(1)}};}
    MatrixPP parametric_path_constraints_hessian(VectorF const &, VectorU const &, VectorPar const &, Real,
      VectorX const & lambda) const override
    {
      MatrixPP H(MatrixPP::Zero());
      H(1, 3) = H(3, 1) = -lambda(0);
      return H;
    }

    // The speed, at the nodes
    Integer state_constraints_number() const override {return 1;}
    VectorX state_constraints_upper() const override {return VectorX::Constant(1, V_MAX);}
    VectorX parametric_state_constraints(VectorF const & x, VectorPar const & p, Real) const override
    {return VectorX::Constant(1, x(1) + B*p(0));}
    MatrixX parametric_state_constraints_jacobian(VectorF const &, VectorPar const &, Real) const override
    {return MatrixX{{0.0, 1.0, B}};}
    MatrixQP parametric_state_constraints_hessian(VectorF const &, VectorPar const &, Real, VectorX const &) const override
    {return MatrixQP::Zero();}
  };

} // namespace TestOCP

#endif // TESTS_OPTIMAL_CONTROL_PROBLEMS_HH

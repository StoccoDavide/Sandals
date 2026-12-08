/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Sandals project is distributed under the BSD 2-Clause License.                            *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <memory>
#include <string>

#include <gtest/gtest.h>

#include "Sandals/Ipopt.hh"
#include "Sandals/RungeKutta/RadauIIA3.hh"
#include "Sandals/RungeKutta/RadauIIA5.hh"
#include "Sandals/RungeKutta/GaussLegendre4.hh"

#include "OptimalControlProblems.hh"
#include "PendulumProblems.hh"

using namespace Sandals;
using namespace TestOCP;

using VectorX = Eigen::Vector<Real, Eigen::Dynamic>;
using Vector1 = Eigen::Vector<Real, 1>;
using Vector2 = Eigen::Vector<Real, 2>;

// Quiet and tight IPOPT options (exact Hessian unless overridden)
IpoptOptions quiet_options()
{
  IpoptOptions opts;
  opts.integers["print_level"] = std::getenv("SANDALS_IPOPT_DEBUG") ? 5 : 0; // SANDALS_IPOPT_DEBUG=1 prints the iterations
  opts.strings["sb"] = "yes";
  opts.numerics["tol"] = 1.0e-12;
  return opts;
}

// Rest-to-rest double integrator: optimal u = 6 - 12 t, J* = 6.
template <typename TableauType, Integer S = TableauType::Vector::RowsAtCompileTime>
std::unique_ptr<Collocation<Real, S, 2, 1>> rest_to_rest(Integer const n, Real & J)
{
  auto ocp = std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, 0.0), Vector2(1.0, 0.0));
  auto nlp = std::make_unique<Collocation<Real, S, 2, 1>>(ocp, TableauType(), n);
  nlp->guess([] (Real t) {return Vector2(t, 1.0);}, [] (Real) {return Vector1(0.0);});
  EXPECT_EQ(ipopt_solve(*nlp, quiet_options(), J), Ipopt::Solve_Succeeded);
  return nlp;
}

TEST(Ipopt, WarmStartFromAPreviousSolve) {
  // Restarting from an optimal solution and its multipliers, IPOPT stays there in a few iterations
  auto ocp = std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, 0.0), Vector2(1.0, 0.0));
  Collocation<Real, 3, 2, 1> nlp(ocp, RadauIIA5Tableau<Real>(), 20);
  nlp.guess([] (Real t) {return Vector2(t, 1.0);}, [] (Real) {return Vector1(0.0);});
  IpoptResult const cold{ipopt_solve(nlp, quiet_options())};
  ASSERT_TRUE(cold.optimal());
  EXPECT_EQ(cold.lambda.size(), nlp.constraints_number());
  IpoptResult const warm{ipopt_solve(nlp, quiet_options(), &cold)};
  ASSERT_TRUE(warm.optimal());
  EXPECT_NEAR(warm.objective, cold.objective, 1.0e-10);
  EXPECT_LE(warm.iterations(), 2);
  EXPECT_LT(warm.iterations(), cold.iterations());
}

TEST(Ipopt, DoubleIntegratorRestToRest) {
  Real J20, J10, J40, J40_gl;
  auto nlp{rest_to_rest<RadauIIA5Tableau<Real>>(20, J20)};
  EXPECT_NEAR(J20, 6.0, 2.0e-2);

  // Boundary conditions and the analytical control (at the intervals midpoints)
  VectorX const & z{nlp->guess()};
  EXPECT_LT((nlp->x(z, 0) - Vector2(0.0, 0.0)).norm(), 1.0e-8);
  EXPECT_LT((nlp->x(z, 20) - Vector2(1.0, 0.0)).norm(), 1.0e-8);
  for (Integer k{0}; k < 20; ++k) {
    Real const t_mid{(nlp->t_mesh()(k) + nlp->t_mesh()(k+1))/2.0};
    EXPECT_NEAR(nlp->u(z, k)(0), 6.0 - 12.0*t_mid, 5.0e-2) << "interval " << k;
  }

  // The objective converges to the analytical optimum with mesh refinement
  rest_to_rest<RadauIIA5Tableau<Real>>(10, J10);
  rest_to_rest<RadauIIA5Tableau<Real>>(40, J40);
  rest_to_rest<GaussLegendre4Tableau<Real>>(40, J40_gl);
  EXPECT_LT(std::abs(J40 - 6.0), std::abs(J10 - 6.0)/8.0);
  EXPECT_NEAR(J40_gl, 6.0, 1.0e-2);
}

TEST(Ipopt, BrysonDenham) {
  // State constrained x0 <= 1/9, J* = 4/(9 * (1/9)) = 4
  auto ocp = std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, 1.0), Vector2(0.0, -1.0));
  Real const inf{std::numeric_limits<Real>::infinity()};
  ocp->x_bounds(Vector2(-inf, -inf), Vector2(1.0/9.0, inf));
  Collocation<Real, 3, 2, 1> nlp(ocp, RadauIIA5Tableau<Real>(), 60);
  nlp.guess([] (Real t) {return Vector2(0.0, 1.0 - 2.0*t);}, [] (Real) {return Vector1(-2.0);});
  Real J;
  ASSERT_EQ(ipopt_solve(nlp, quiet_options(), J), Ipopt::Solve_Succeeded);
  EXPECT_NEAR(J, 4.0, 2.0e-2);
  auto const X{nlp.x_mesh(nlp.guess())};
  EXPECT_LE(X.row(0).maxCoeff(), 1.0/9.0 + 1.0e-8);
  EXPECT_NEAR(X.row(0).maxCoeff(), 1.0/9.0, 1.0e-6); // the constraint is active
}

TEST(Ipopt, DAEMatchesEquivalentODE) {
  // The index-1 DAE (x, z = x^2) and the ODE x' = -x + x^2 + u give the same optimum with RadauIIA
  Integer const n{20};
  auto dae = std::make_shared<SemiLinearDAEOCP>(0.5, 2.0);
  auto ode = std::make_shared<SemiLinearODEOCP>(0.5, 2.0);
  Collocation<Real, 3, 2, 1> nlp_dae(dae, RadauIIA5Tableau<Real>(), n);
  Collocation<Real, 3, 1, 1> nlp_ode(ode, RadauIIA5Tableau<Real>(), n);
  ASSERT_TRUE(nlp_dae.simulate_guess(Vector2(0.5, 0.25), [] (Real) {return Vector1(0.0);}));
  ASSERT_TRUE(nlp_ode.simulate_guess(Vector1(0.5), [] (Real) {return Vector1(0.0);}));

  Real J_dae, J_ode;
  IpoptOptions dbg{quiet_options()};
  if (std::getenv("SANDALS_IPOPT_DEBUG")) {dbg.integers["print_level"] = 5;}
  ASSERT_EQ(ipopt_solve(nlp_dae, dbg, J_dae), Ipopt::Solve_Succeeded);
  ASSERT_EQ(ipopt_solve(nlp_ode, quiet_options(), J_ode), Ipopt::Solve_Succeeded);
  EXPECT_NEAR(J_dae, J_ode, 1.0e-8);
  EXPECT_LT(J_dae, 0.5*0.5*2.0); // better than doing nothing with x = 0.5 constant (rough bound)

  auto const X{nlp_dae.x_mesh(nlp_dae.guess())};
  auto const Y{nlp_ode.x_mesh(nlp_ode.guess())};
  EXPECT_LT((X.row(0) - Y.row(0)).norm(), 1.0e-6);
  EXPECT_LT((X.row(1) - X.row(0).cwiseProduct(X.row(0))).norm(), 1.0e-8); // algebraic constraint at nodes
  EXPECT_LT((nlp_dae.u_mesh(nlp_dae.guess()) - nlp_ode.u_mesh(nlp_ode.guess())).norm(), 1.0e-6);
}

TEST(Ipopt, VanDerPolConstraints) {
  auto ocp = std::make_shared<VanDerPolOCP>(5.0);
  Collocation<Real, 3, 2, 1> nlp(ocp, RadauIIA5Tableau<Real>(), 50);
  ASSERT_TRUE(nlp.simulate_guess(Vector2(1.0, 0.0), [] (Real) {return Vector1(0.0);}));
  Real J;
  ASSERT_EQ(ipopt_solve(nlp, quiet_options(), J), Ipopt::Solve_Succeeded);

  VectorX const & z{nlp.guess()};
  VectorX z_l, z_u, c_l, c_u;
  nlp.bounds(z_l, z_u, c_l, c_u);
  VectorX const c{nlp.constraints(z)};
  EXPECT_LT((c - c.cwiseMax(c_l).cwiseMin(c_u)).lpNorm<Eigen::Infinity>(), 1.0e-8); // feasibility
  EXPECT_LT((z - z.cwiseMax(z_l).cwiseMin(z_u)).lpNorm<Eigen::Infinity>(), 1.0e-8);
  EXPECT_LT((nlp.x(z, 0) - Vector2(1.0, 0.0)).norm(), 1.0e-8);
  EXPECT_NEAR(J, nlp.objective(z), 1.0e-12);

  // Values-only problem (finite differences derivatives) and limited-memory Hessian reach the same optimum
  auto ocp_fd = std::make_shared<VanDerPolOCPValuesOnly>(5.0);
  ocp_fd->u_bounds(Vector1(-1.5), Vector1(1.5));
  Collocation<Real, 3, 2, 1> nlp_fd(ocp_fd, RadauIIA5Tableau<Real>(), 50);
  ASSERT_TRUE(nlp_fd.simulate_guess(Vector2(1.0, 0.0), [] (Real) {return Vector1(0.0);}));
  Real J_fd;
  IpoptOptions opts_fd{quiet_options()};
  opts_fd.numerics["tol"] = 1.0e-10; // finite differences derivatives
  EXPECT_EQ(ipopt_solve(nlp_fd, opts_fd, J_fd), Ipopt::Solve_Succeeded);
  EXPECT_NEAR(J_fd, J, 1.0e-5);

  Collocation<Real, 3, 2, 1> nlp_lbfgs(ocp, RadauIIA5Tableau<Real>(), 50);
  ASSERT_TRUE(nlp_lbfgs.simulate_guess(Vector2(1.0, 0.0), [] (Real) {return Vector1(0.0);}));
  IpoptOptions opts_lbfgs{quiet_options()};
  opts_lbfgs.strings["hessian_approximation"] = "limited-memory";
  opts_lbfgs.numerics["tol"] = 1.0e-10; // approximate Hessian
  opts_lbfgs.integers["max_iter"] = 1000;
  Real J_lbfgs;
  EXPECT_EQ(ipopt_solve(nlp_lbfgs, opts_lbfgs, J_lbfgs), Ipopt::Solve_Succeeded);
  EXPECT_NEAR(J_lbfgs, J, 1.0e-5);
}

/*\
 |  Pendulum swing-up in Cartesian coordinates (index 3, 2, 1, 0), validated against the angle ODE
\*/

// Swing-up guess: theta from 0 to pi with zero velocity at the ends, consistent tension.
struct SwingUpGuess
{
  Real T;

  Real theta(Real const t) const {return M_PI*(1.0 - std::cos(M_PI*t/T))/2.0;}
  Real omega(Real const t) const {return M_PI*M_PI/(2.0*T)*std::sin(M_PI*t/T);}

  Vector2 angle(Real const t) const {return Vector2(this->theta(t), this->omega(t));}

  template <Integer N>
  Eigen::Vector<Real, N> cartesian(Real const t) const
  {
    Real const q{this->theta(t)}, w{this->omega(t)};
    Eigen::Vector<Real, N> x;
    x(X)  = std::sin(q);
    x(Y)  = -std::cos(q);
    x(VX) = w*std::cos(q);
    x(VY) = w*std::sin(q);
    if constexpr (N > LAMBDA) {x(LAMBDA) = (9.81*std::cos(q) + w*w)/2.0;}
    return x;
  }
};

// Result of a swing-up solve on the mesh nodes.
struct SwingUpResult
{
  bool succeeded{true};
  Real J{0.0};
  Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic> X; // States (rows) at the nodes (columns)
  Eigen::Matrix<Real, 1, Eigen::Dynamic> U;              // Piecewise-constant control
  VectorX t_mesh;
  Real mu_max{0.0};                                      // Largest projection multiplier

  // Largest violation of h0 = x^2 + y^2 - 1 and h1 = x vx + y vy at the nodes after the first one
  Real position_drift() const
  {
    Real drift{0.0};
    for (Integer k{1}; k < X.cols(); ++k) {drift = std::max(drift, std::abs(X(X_, k)*X(X_, k) + X(Y_, k)*X(Y_, k) - 1.0));}
    return drift;
  }
  Real velocity_drift() const
  {
    Real drift{0.0};
    for (Integer k{1}; k < X.cols(); ++k) {drift = std::max(drift, std::abs(X(X_, k)*X(VX_, k) + X(Y_, k)*X(VY_, k)));}
    return drift;
  }

private:
  static constexpr Integer X_{TestOCP::X}, Y_{TestOCP::Y}, VX_{TestOCP::VX}, VY_{TestOCP::VY};
};

// Solve the swing-up with RadauIIA5 on n intervals, with continuation on the control bound (each
// solve is warm-started from the previous one).
template <typename System>
SwingUpResult solve_swing_up(Real const T, Integer const n, std::vector<Real> const & u_max_sequence,
                             IpoptOptions const & opts = quiet_options())
{
  using OCP = PendulumSwingUpOCP<System>;
  constexpr Integer N{OCP::N}, M{OCP::M};

  auto ocp = std::make_shared<OCP>(T);
  Collocation<Real, 3, N, 1, M> nlp(ocp, RadauIIA5Tableau<Real>(), n);
  SwingUpGuess const guess{T};
  nlp.guess([&guess] (Real t) {return guess.cartesian<N>(t);}, [] (Real) {return Vector1(0.0);});

  SwingUpResult result;
  for (Real const u_max : u_max_sequence) {
    ocp->u_bounds(Vector1(-u_max), Vector1(u_max));
    result.succeeded = result.succeeded && ipopt_solve(nlp, opts, result.J) == Ipopt::Solve_Succeeded;
  }
  result.X = nlp.x_mesh(nlp.guess());
  result.U = nlp.u_mesh(nlp.guess());
  result.t_mesh = nlp.t_mesh();
  for (Integer k{0}; k < n; ++k) {
    if constexpr (M > 0) {result.mu_max = std::max(result.mu_max, nlp.mu(nlp.guess(), k).cwiseAbs().maxCoeff());}
  }
  return result;
}

// Reference: the same problem on the angle ODE.
SwingUpResult solve_angle_ode(Real const T, Integer const n, std::vector<Real> const & u_max_sequence)
{
  auto ocp = std::make_shared<PendulumAngleOCP>(T);
  Collocation<Real, 3, 2, 1> nlp(ocp, RadauIIA5Tableau<Real>(), n);
  SwingUpGuess const guess{T};
  nlp.guess([&guess] (Real t) {return guess.angle(t);}, [] (Real) {return Vector1(0.0);});

  SwingUpResult result;
  for (Real const u_max : u_max_sequence) {
    ocp->u_bounds(Vector1(-u_max), Vector1(u_max));
    result.succeeded = result.succeeded && ipopt_solve(nlp, quiet_options(), result.J) == Ipopt::Solve_Succeeded;
  }
  result.U = nlp.u_mesh(nlp.guess());
  result.t_mesh = nlp.t_mesh();
  return result;
}

// Replay piecewise-constant controls on the angle ODE with fine RK4 steps: returns (theta(T), omega(T)).
Vector2 replay_on_angle_ode(Eigen::Matrix<Real, 1, Eigen::Dynamic> const & U, VectorX const & mesh)
{
  PendulumAngle p;
  Vector2 x(0.0, 0.0);
  for (Integer k{0}; k < U.cols(); ++k) {
    Vector1 const u(U(0, k));
    Real const h{(mesh(k+1) - mesh(k))/200.0};
    Real t{mesh(k)};
    for (Integer s{0}; s < 200; ++s, t += h) {
      Vector2 const k1{p.f(x, u, t)}, k2{p.f(x + h/2.0*k1, u, t)}, k3{p.f(x + h/2.0*k2, u, t)}, k4{p.f(x + h*k3, u, t)};
      x += h/6.0*(k1 + 2.0*k2 + 2.0*k3 + k4);
    }
  }
  return x;
}

// Angle error modulo full turns (the final conditions do not count revolutions).
Real angle_error(Real const theta, Real const target) {return std::abs(std::remainder(theta - target, 2.0*M_PI));}

Real const UNBOUNDED{std::numeric_limits<Real>::infinity()};

TEST(Ipopt, Index3PendulumUnbounded) {
  // The index-3 DAE solved directly converges to the ODE optimum. The position constraint is exact at
  // the nodes, the hidden velocity constraint converges as O(h^3). The KKT system of the index-3
  // collocation is ill conditioned: with n = 80 the dual infeasibility stagnates at 2e-11 - 2e-10
  // once the optimum is reached (steps ~1e-10), above the default tolerance 1e-12.
  IpoptOptions opts{quiet_options()};
  opts.numerics["tol"] = 1.0e-10;
  Real velocity_drift_previous{0.0};
  for (Integer n : {20, 40, 80}) {
    SwingUpResult const ode{solve_angle_ode(2.0, n, {UNBOUNDED})};
    SwingUpResult const dae{solve_swing_up<PendulumIndex3>(2.0, n, {UNBOUNDED}, opts)};
    ASSERT_TRUE(ode.succeeded && dae.succeeded) << "n = " << n;
    if (n >= 40) {EXPECT_NEAR(dae.J, ode.J, 1.0e-4*ode.J) << "n = " << n;}
    EXPECT_LT(dae.position_drift(), 1.0e-9);
    if (velocity_drift_previous > 0.0) {EXPECT_GT(velocity_drift_previous/dae.velocity_drift(), 6.0) << "n = " << n;}
    velocity_drift_previous = dae.velocity_drift();
    EXPECT_NEAR(dae.X(Y, n), 1.0, 1.0e-9); // upright
  }
}

// Index-reduced formulations with the projection on the invariants: the invariants hold exactly at
// the nodes, the projection multipliers vanish as the mesh is refined (here O(h^6)), and the optimum
// converges to the ODE one.
template <typename System>
void check_reduced_with_invariants(std::string const & name)
{
  SCOPED_TRACE(name);
  SwingUpResult const ode{solve_angle_ode(2.0, 40, {UNBOUNDED})};
  SwingUpResult const coarse{solve_swing_up<System>(2.0, 20, {UNBOUNDED})};
  SwingUpResult const fine{solve_swing_up<System>(2.0, 40, {UNBOUNDED})};
  ASSERT_TRUE(ode.succeeded && coarse.succeeded && fine.succeeded);

  EXPECT_NEAR(fine.J, ode.J, 2.0e-5*ode.J);
  EXPECT_LT(fine.position_drift(), 1.0e-12);
  if constexpr (System::invariants_number() > 1) {EXPECT_LT(fine.velocity_drift(), 1.0e-12);}
  EXPECT_GT(coarse.mu_max/fine.mu_max, 16.0);
  EXPECT_NEAR(fine.X(Y, 40), 1.0, 1.0e-12); // upright
}

TEST(Ipopt, ReducedIndexWithInvariants) {
  check_reduced_with_invariants<PendulumIndex2<1>>("index 2 + position invariant");
  check_reduced_with_invariants<PendulumIndex1<2>>("index 1 + position and velocity invariants");
  check_reduced_with_invariants<PendulumIndex0<2>>("index 0 + position and velocity invariants");
}

TEST(Ipopt, ReducedIndexDriftsWithoutInvariants) {
  // Without the projection the lost constraints drift (by the local error), with it they are exact
  Integer const n{40};
  SwingUpResult const index2{solve_swing_up<PendulumIndex2<0>>(2.0, n, {UNBOUNDED})};
  SwingUpResult const index1{solve_swing_up<PendulumIndex1<0>>(2.0, n, {UNBOUNDED})};
  SwingUpResult const index0{solve_swing_up<PendulumIndex0<0>>(2.0, n, {UNBOUNDED})};
  ASSERT_TRUE(index2.succeeded && index1.succeeded && index0.succeeded);
  EXPECT_GT(index2.position_drift(), 1.0e-7);
  EXPECT_GT(index1.position_drift(), 1.0e-7);
  EXPECT_GT(index1.velocity_drift(), 1.0e-7);
  EXPECT_GT(index0.position_drift(), 1.0e-7);
}

TEST(Ipopt, Index1AndIndex0AgreeWithInvariants) {
  // RadauIIA eliminates lambda exactly at the stages, so the index-1 DAE and the index-0 ODE give the
  // same discrete solution
  SwingUpResult const index1{solve_swing_up<PendulumIndex1<2>>(2.0, 40, {UNBOUNDED})};
  SwingUpResult const index0{solve_swing_up<PendulumIndex0<2>>(2.0, 40, {UNBOUNDED})};
  ASSERT_TRUE(index1.succeeded && index0.succeeded);
  EXPECT_NEAR(index1.J, index0.J, 1.0e-9*index0.J);
  EXPECT_LT((index1.X.topRows(4) - index0.X).lpNorm<Eigen::Infinity>(), 1.0e-8);
  EXPECT_LT((index1.U - index0.U).lpNorm<Eigen::Infinity>(), 1.0e-7);
}

TEST(Ipopt, ReducedIndexBoundedContinuation) {
  // Bounded control |u| <= 4 needs several swings: continuation on the bound from the unbounded
  // solution. With the projection on the invariants the reduced formulations solve it robustly (the
  // index-0 one fails without the invariants, and the index-3 one is sensitive to rounding, so that
  // different builds may end in different local minima). The control is replayed on the angle ODE.
  std::vector<Real> const continuation{UNBOUNDED, 6.0, 4.0};
  SwingUpResult const ode{solve_angle_ode(5.0, 80, continuation)};
  ASSERT_TRUE(ode.succeeded);

  auto check = [&] (SwingUpResult const & result, std::string const & name) {
    SCOPED_TRACE(name);
    ASSERT_TRUE(result.succeeded);
    EXPECT_NEAR(result.J, ode.J, 1.0e-3*ode.J);
    EXPECT_NEAR(result.U.cwiseAbs().maxCoeff(), 4.0, 1.0e-6); // the bound is active
    EXPECT_LT(result.position_drift(), 1.0e-12);
    EXPECT_LT(result.velocity_drift(), 1.0e-12);
    Vector2 const x_end{replay_on_angle_ode(result.U, result.t_mesh)};
    EXPECT_LT(angle_error(x_end(0), M_PI), 5.0e-2);
    EXPECT_LT(std::abs(x_end(1)), 1.0e-1);
  };
  check(solve_swing_up<PendulumIndex1<2>>(5.0, 80, continuation), "index 1 + invariants");
  check(solve_swing_up<PendulumIndex0<2>>(5.0, 80, continuation), "index 0 + invariants");
}

TEST(Ipopt, DerivativeChecker) {
  // IPOPT's own second-order derivative checker on the transcription (exact derivatives)
  auto ocp = std::make_shared<VanDerPolOCP>(1.0);
  Collocation<Real, 2, 2, 1> nlp(ocp, RadauIIA3Tableau<Real>(), 5);
  ASSERT_TRUE(nlp.simulate_guess(Vector2(1.0, 0.0), [] (Real t) {return Vector1(0.2*t);}));
  // Move away from zero components, where forward differences of quadratic terms are inaccurate
  VectorX z{nlp.guess()};
  for (Integer i{0}; i < z.size(); ++i) {z(i) += 0.1 + 0.05*std::sin(Real(i));}
  nlp.guess(z);
  IpoptOptions opts{quiet_options()};
  opts.strings["derivative_test"] = "second-order";
  // Forward differences: evaluate at the guess (no random perturbation) with a matching tolerance
  opts.numerics["point_perturbation_radius"] = 0.0;
  opts.numerics["derivative_test_perturbation"] = 1.0e-7;
  opts.numerics["derivative_test_tol"] = 1.0e-4;
  opts.integers["max_iter"] = 0;
  opts.strings["output_file"] = "test_ipopt_derivative_check.txt"; // the checker reports to the journal
  opts.integers["file_print_level"] = 5;
  Real J;
  ipopt_solve(nlp, opts, J);
  std::ifstream log("test_ipopt_derivative_check.txt");
  ASSERT_TRUE(log.good());
  std::string text((std::istreambuf_iterator<char>(log)), std::istreambuf_iterator<char>());
  EXPECT_NE(text.find("No errors detected by derivative checker"), std::string::npos)
    << text.substr(0, std::min<std::size_t>(text.size(), 4000));
}

/*\
 |  Multipliers of a pure state constraint (Huber, Gerdts and Bertolazzi, 2018, Section 6.1)
\*/

// Bryson-Denham problem with the state constraint y1 <= 1/9 written as a pure state constraint q,
// imposed at the nodes
class BrysonDenhamOCP : public DoubleIntegratorOCP
{
public:
  static constexpr Real L{1.0/9.0}; // bound on y1

  BrysonDenhamOCP() : DoubleIntegratorOCP(Vector2(0.0, 1.0), Vector2(0.0, -1.0)) {}

  Integer state_constraints_number() const override {return 1;}
  VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, x(0));}
  VectorX state_constraints_upper() const override {return VectorX::Constant(1, L);}
  MatrixX state_constraints_jacobian(VectorF const &, Real) const override {return MatrixX{{1.0, 0.0}};}
  MatrixF state_constraints_hessian(VectorF const &, Real, VectorX const &) const override {return MatrixF::Zero();}

  // Analytic solution: control, states, and costate (p1 left of the jumps at 1/3 and 2/3)
  static Real u(Real const t) {return t <= 1.0/3.0 ? 18.0*t - 6.0 : (t < 2.0/3.0 ? 0.0 : -18.0*t + 12.0);}
  static Vector2 y(Real const t)
  {
    if (t <= 1.0/3.0) {Real const s{1.0 - 3.0*t}; return Vector2(L*(1.0 - s*s*s), s*s);}
    if (t < 2.0/3.0) {return Vector2(L, 0.0);}
    Real const s{3.0*t - 2.0};
    return Vector2(L*(1.0 - s*s*s), -s*s);
  }
  static Vector2 p_left(Real const t) {return Vector2(t <= 1.0/3.0 + 1.0e-12 ? 18.0 : (t <= 2.0/3.0 + 1.0e-12 ? 0.0 : -18.0), -u(t));}
};

TEST(Ipopt, PureStateConstraintMultipliers) {
  // Minimum energy with y1 <= 1/9, a state constraint of order 2: u = 18t - 6 on [0, 1/3], 0 on the
  // boundary arc, 12 - 18t on [2/3, 1], J* = 4. The measure has masses 18 at 1/3 and at 2/3 and no
  // density on the boundary arc; the costate p1 = 18 - eta jumps by -18 there, p2 = -u is continuous.
  // With 60 intervals the junctions are the nodes 20 and 40. All the errors below are O(h^2) (the
  // order of the piecewise-constant controls): they shrink by 4 when the mesh is halved.
  Integer const n{60}, S{3}, j_1{20}, j_2{40};
  Real const h{1.0/n};
  RadauIIA5Tableau<Real> const tableau;
  auto const solve = [&tableau, n] (std::shared_ptr<BrysonDenhamOCP> const & ocp, bool const scaling) {
    auto nlp{std::make_unique<Collocation<Real, 3, 2, 1>>(ocp, tableau, n)};
    nlp->enable_scaling(scaling);
    nlp->guess([] (Real t) {return Vector2(0.0, 1.0 - 2.0*t);}, [] (Real) {return Vector1(-2.0);});
    IpoptResult const result{ipopt_solve(*nlp, quiet_options())};
    EXPECT_TRUE(result.optimal());
    return std::make_pair(std::move(nlp), result);
  };
  auto const [nlp, result] = solve(std::make_shared<BrysonDenhamOCP>(), false);
  ASSERT_TRUE(result.optimal());
  EXPECT_EQ(nlp->state_constraints_number(), 1);
  EXPECT_NEAR(result.objective, 4.0, 3.0e-3); // 4.0025

  // Controls (at the midpoints) and states (at the nodes) against the analytic solution
  VectorX const & z{nlp->guess()};
  for (Integer k{0}; k < n; ++k) {EXPECT_NEAR(nlp->u(z, k)(0), BrysonDenhamOCP::u((k + 0.5)*h), 6.0e-3) << "interval " << k;}
  for (Integer k{0}; k <= n; ++k) {EXPECT_LT((nlp->x(z, k) - BrysonDenhamOCP::y(k*h)).lpNorm<Eigen::Infinity>(), 1.0e-3) << "node " << k;}

  // The masses of q: 18 around each junction (here all at the junction node, 18.0225), none elsewhere
  auto const m{nlp->multipliers(z, result.lambda)};
  Eigen::RowVectorXd const eta{m.state.row(0)};
  EXPECT_TRUE((eta.array() >= -1.0e-12).all());
  EXPECT_NEAR(eta.segment(j_1 - 3, 7).sum(), 18.0, 3.0e-2);
  EXPECT_NEAR(eta.segment(j_2 - 3, 7).sum(), 18.0, 3.0e-2);
  EXPECT_NEAR(eta.sum(), 36.0, 6.0e-2);
  EXPECT_LT(eta.sum() - eta.segment(j_1 - 3, 7).sum() - eta.segment(j_2 - 3, 7).sum(), 1.0e-6);

  // The costate at the nodes (left limits, node 0 from the boundary multipliers) and minus the
  // densities of the dynamics at the stage points, away from the junctions
  for (Integer k{0}; k <= n; ++k) {
    if (std::abs(k - j_1) <= 1 || std::abs(k - j_2) <= 1) {continue;}
    EXPECT_LT((m.costate.col(k) - BrysonDenhamOCP::p_left(k*h)).lpNorm<Eigen::Infinity>(), 3.0e-2) << "node " << k; // 0.0225
    if (k == n) {continue;}
    for (Integer i{0}; i < S; ++i) {
      Real const t{(k + tableau.c(i))*h};
      EXPECT_LT((m.dynamics.col(k*S + i) + BrysonDenhamOCP::p_left(t)).lpNorm<Eigen::Infinity>(), 3.0e-2) << "interval " << k;
    }
  }

  // Both sides of the jumps: p1 drops by the mass at the node (exactly, since p1' = 0 between the
  // nodes), by about 18; p2 = -u is continuous, zero at the junctions, and follows -u on both sides
  for (Integer const j : {j_1, j_2}) {
    EXPECT_NEAR(m.costate(0, j) - m.costate(0, j + 1), 18.0, 3.0e-2);
    EXPECT_NEAR(m.costate(0, j) - eta(j) - m.costate(0, j + 1), 0.0, 1.0e-6);
    for (Integer const k : {j - 1, j, j + 1}) {EXPECT_NEAR(m.costate(1, k), -BrysonDenhamOCP::u(k*h), 3.0e-2) << "node " << k;}
  }
  EXPECT_NEAR(m.costate(0, j_1), 18.0, 3.0e-2);
  EXPECT_NEAR(m.costate(0, j_1 + 1), 0.0, 1.0e-6);
  EXPECT_NEAR(m.costate(0, j_2 + 1), -18.0, 3.0e-2);

  // The multipliers returned by IPOPT are those of the unscaled problem: the same with the scaling
  auto const ocp_scaled{std::make_shared<BrysonDenhamOCP>()};
  ocp_scaled->nominal(Vector2(0.1, 1.0), Vector1(10.0));
  auto const [nlp_scaled, result_scaled] = solve(ocp_scaled, true);
  ASSERT_TRUE(nlp_scaled->scaled());
  auto const m_scaled{nlp_scaled->multipliers(result_scaled.lambda)};
  EXPECT_LT((m_scaled.state - m.state).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m_scaled.costate.rightCols(n) - m.costate.rightCols(n)).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m_scaled.dynamics - m.dynamics).lpNorm<Eigen::Infinity>(), 1.0e-6);
}

TEST(Ipopt, PureStateConstraintExport) {
  // Not a check: with SANDALS_BRYSON_DIR set, writes the solutions of PureStateConstraintMultipliers
  // with 30 and 120 intervals to <dir>/bryson_N<n>.csv, one row per node and stage point: t, node (1
  // at the nodes), x = y1, v = y2, u, the costate p = (px, pv) left (_m) and right (_p) of the node
  // (equal at the stage points, minus the densities of the dynamics; at t = 0 both are the right
  // limit), and the mass eta of q at the node (zero at the stage points)
  char const * dir{std::getenv("SANDALS_BRYSON_DIR")};
  if (dir == nullptr) {GTEST_SKIP() << "SANDALS_BRYSON_DIR not set";}
  RadauIIA5Tableau<Real> const tableau;
  for (Integer const n : {30, 120}) {
    Collocation<Real, 3, 2, 1> nlp(std::make_shared<BrysonDenhamOCP>(), tableau, n);
    nlp.guess([] (Real t) {return Vector2(0.0, 1.0 - 2.0*t);}, [] (Real) {return Vector1(-2.0);});
    IpoptResult const result{ipopt_solve(nlp, quiet_options())};
    ASSERT_TRUE(result.optimal());
    VectorX const & z{nlp.guess()};
    auto const m{nlp.multipliers(z, result.lambda)};
    auto const & t_mesh{nlp.t_mesh()};
    std::ofstream out(std::string(dir) + "/bryson_N" + std::to_string(n) + ".csv");
    out << std::setprecision(17) << "t,node,x,v,u,px_m,px_p,pv_m,pv_p,eta\n";
    auto const row = [&out] (Real const t, bool const node, Vector2 const & x, Real const u, Vector2 const & p_m,
      Vector2 const & p_p, Real const eta) {
      out << t << "," << node << "," << x(0) << "," << x(1) << "," << u << "," << p_m(0) << "," << p_p(0) << ","
          << p_m(1) << "," << p_p(1) << "," << eta << "\n";
    };
    row(t_mesh(0), true, nlp.x(z, 0), nlp.u(z, 0)(0), m.costate_right.col(0), m.costate_right.col(0), m.state(0, 0));
    for (Integer k{0}; k < n; ++k) {
      for (Integer i{0}; i < 2; ++i) { // the last stage point is the node k + 1
        Vector2 x_i{nlp.x(z, k)};
        for (Integer j{0}; j < 3; ++j) {x_i += tableau.A(i, j)*z.template segment<2>(nlp.K_index(k, j));}
        Vector2 const p_i{-m.dynamics.col(3*k + i)};
        row(t_mesh(k) + tableau.c(i)*(t_mesh(k + 1) - t_mesh(k)), false, x_i, nlp.u(z, k)(0), p_i, p_i, 0.0);
      }
      row(t_mesh(k + 1), true, nlp.x(z, k + 1), nlp.u(z, k)(0), m.costate.col(k + 1), m.costate_right.col(k + 1), m.state(0, k + 1));
    }
  }
}

TEST(Ipopt, StateBoundMultipliers) {
  // The same problem with y1 <= 1/9 given as a bound on the states, imposed by IPOPT as a bound of
  // the variables x_k: the NLP is the same, and the bound multipliers beta_k = z_U - z_L are the
  // masses of the q version (18 at the junction nodes 20 and 40), with the same sign (positive at an
  // upper bound, negative at a lower one) and the same jump of the costate.
  Integer const n{60}, j_1{20}, j_2{40};
  Real const inf{std::numeric_limits<Real>::infinity()}, L{BrysonDenhamOCP::L};
  RadauIIA5Tableau<Real> const tableau;
  auto const solve = [&tableau, n] (std::shared_ptr<DoubleIntegratorOCP> const & ocp, Real const sign, bool const scaling) {
    auto nlp{std::make_unique<Collocation<Real, 3, 2, 1>>(ocp, tableau, n)};
    nlp->enable_scaling(scaling);
    nlp->guess([sign] (Real t) {return Vector2(0.0, sign*(1.0 - 2.0*t));}, [sign] (Real) {return Vector1(-2.0*sign);});
    IpoptResult const result{ipopt_solve(*nlp, quiet_options())};
    EXPECT_TRUE(result.optimal());
    return std::make_pair(std::move(nlp), result);
  };

  // Reference: the bound as a pure state constraint q
  auto const [nlp_q, result_q] = solve(std::make_shared<BrysonDenhamOCP>(), 1.0, false);
  ASSERT_TRUE(result_q.optimal());
  auto const m_q{nlp_q->multipliers(result_q)};

  // The bound on the states
  auto const ocp{std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, 1.0), Vector2(0.0, -1.0))};
  ocp->x_bounds(Vector2(-inf, -inf), Vector2(L, inf));
  auto const [nlp, result] = solve(ocp, 1.0, false);
  ASSERT_TRUE(result.optimal());
  EXPECT_EQ(nlp->state_constraints_number(), 0);
  EXPECT_NEAR(result.objective, result_q.objective, 1.0e-9);
  VectorX const & z{nlp->guess()};
  auto const m{nlp->multipliers(result)};
  EXPECT_EQ(m.state.rows(), 0);
  ASSERT_EQ(m.bounds.cols(), n + 1);

  // The masses: those of q, at the junction nodes only, and none on the unbounded y2
  Eigen::RowVectorXd const beta{m.bounds.row(0)};
  EXPECT_LT((beta - m_q.state.row(0)).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_NEAR(beta(j_1), 18.0, 3.0e-2);
  EXPECT_NEAR(beta(j_2), 18.0, 3.0e-2);
  EXPECT_LT(beta.sum() - beta(j_1) - beta(j_2), 1.0e-6);
  EXPECT_TRUE((beta.array() >= -1.0e-12).all());
  EXPECT_LT(m.bounds.row(1).lpNorm<Eigen::Infinity>(), 1.0e-12);

  // The costate and its right limits are those of the q version; p1 jumps by the mass at the node
  // (exactly, p1' = 0), and the right limit at a junction is the left limit at the next node
  EXPECT_LT((m.costate - m_q.costate).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m.costate_right - m_q.costate_right).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m.dynamics - m_q.dynamics).lpNorm<Eigen::Infinity>(), 1.0e-6);
  for (Integer const j : {j_1, j_2}) {
    EXPECT_NEAR(m.costate(0, j) - m.costate(0, j + 1), 18.0, 3.0e-2);
    EXPECT_NEAR(m.costate(0, j) - beta(j) - m.costate(0, j + 1), 0.0, 1.0e-6);
    EXPECT_NEAR(m.costate_right(0, j), m.costate(0, j + 1), 1.0e-6);
  }

  // The overloads: the bound multipliers given explicitly, the costate right limits without them
  // (which then miss the masses of the bounds), and the masses without the variables
  auto const m_explicit{nlp->multipliers(z, result.lambda, result.z_lower, result.z_upper)};
  EXPECT_EQ((m_explicit.bounds - m.bounds).lpNorm<Eigen::Infinity>(), 0.0);
  EXPECT_EQ((m_explicit.costate_right - m.costate_right).lpNorm<Eigen::Infinity>(), 0.0);
  auto const m_no_bounds{nlp->multipliers(z, result.lambda)};
  EXPECT_TRUE(m_no_bounds.bounds.hasNaN());
  EXPECT_LT((m_no_bounds.costate_right - m.bounds - m.costate_right).lpNorm<Eigen::Infinity>(), 1.0e-12);
  auto const m_lambda{nlp->multipliers(result.lambda, result.z_lower, result.z_upper)};
  EXPECT_EQ((m_lambda.bounds - m.bounds).lpNorm<Eigen::Infinity>(), 0.0);
  EXPECT_TRUE(m_lambda.costate_right.hasNaN());

  // Mirrored problem, y1 >= -1/9 as a lower bound: the masses change sign (beta = -z_L)
  auto const mirror{std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, -1.0), Vector2(0.0, 1.0))};
  mirror->x_bounds(Vector2(-L, -inf), Vector2(inf, inf));
  auto const [nlp_mirror, result_mirror] = solve(mirror, -1.0, false);
  ASSERT_TRUE(result_mirror.optimal());
  auto const m_mirror{nlp_mirror->multipliers(result_mirror)};
  EXPECT_LT((m_mirror.bounds + m.bounds).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m_mirror.costate_right + m.costate_right).lpNorm<Eigen::Infinity>(), 1.0e-6);

  // The bound multipliers returned by IPOPT are those of the unscaled problem too
  auto const ocp_scaled{std::make_shared<DoubleIntegratorOCP>(Vector2(0.0, 1.0), Vector2(0.0, -1.0))};
  ocp_scaled->x_bounds(Vector2(-inf, -inf), Vector2(L, inf));
  ocp_scaled->nominal(Vector2(0.1, 1.0), Vector1(10.0));
  auto const [nlp_scaled, result_scaled] = solve(ocp_scaled, 1.0, true);
  ASSERT_TRUE(nlp_scaled->scaled());
  auto const m_scaled{nlp_scaled->multipliers(result_scaled)};
  EXPECT_LT((m_scaled.bounds - m.bounds).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_LT((m_scaled.costate_right - m.costate_right).lpNorm<Eigen::Infinity>(), 1.0e-6);
}

TEST(Ipopt, MultipleShootingStateConstraint) {
  // The pure state constraint y1 <= 1/9 imposed at the shooting nodes. With linear dynamics, a
  // constant running cost on each interval and one RadauIIA5 step per interval, the multiple shooting
  // NLP is the collocation NLP with the stage equations solved inside the intervals: the same optimum,
  // and the multipliers of q (the masses, 18 at the junction nodes 20 and 40) are the same.
  Integer const n{60}, j_1{20}, j_2{40};
  RadauIIA5Tableau<Real> const tableau;
  auto const ocp{std::make_shared<BrysonDenhamOCP>()};
  auto const x_guess = [] (Real t) {return Vector2(0.0, 1.0 - 2.0*t);};
  auto const u_guess = [] (Real) {return Vector1(-2.0);};

  Collocation<Real, 3, 2, 1> collocation(ocp, tableau, n);
  collocation.guess(x_guess, u_guess);
  IpoptResult const result_c{ipopt_solve(collocation, quiet_options())};
  ASSERT_TRUE(result_c.optimal());

  MultipleShooting<Real, 3, 2, 1> shooting(ocp, tableau, n, 1);
  EXPECT_EQ(shooting.state_constraints_number(), 1);
  shooting.guess(x_guess, u_guess);
  IpoptResult const result_s{ipopt_solve(shooting, quiet_options())};
  ASSERT_TRUE(result_s.optimal());
  EXPECT_NEAR(result_s.objective, result_c.objective, 1.0e-9);

  VectorX const & z_s{shooting.guess()};
  VectorX const & z_c{collocation.guess()};
  EXPECT_LT((shooting.x_mesh(z_s) - collocation.x_mesh(z_c)).lpNorm<Eigen::Infinity>(), 1.0e-8);
  EXPECT_LT((shooting.u_mesh(z_s) - collocation.u_mesh(z_c)).lpNorm<Eigen::Infinity>(), 1.0e-7);
  EXPECT_LE(shooting.x_mesh(z_s).row(0).maxCoeff(), BrysonDenhamOCP::L + 1.0e-8);

  // The masses at the nodes, as they are
  Eigen::RowVectorXd eta(n + 1);
  for (Integer k{0}; k <= n; ++k) {eta(k) = result_s.lambda(shooting.state_row(k));}
  auto const m_c{collocation.multipliers(result_c)};
  EXPECT_LT((eta - m_c.state.row(0)).lpNorm<Eigen::Infinity>(), 1.0e-6);
  EXPECT_NEAR(eta(j_1), 18.0, 3.0e-2);
  EXPECT_NEAR(eta(j_2), 18.0, 3.0e-2);
  EXPECT_LT(eta.sum() - eta(j_1) - eta(j_2), 1.0e-6);
}

/*\
 |  Pure state constraint at the projected nodes: the masses and the projection on the invariants
\*/

// Pendulum version of the Bryson-Denham problem: the bob leaves the bottom with speed V0 and is back
// there at T with the opposite velocity, with minimum control energy and the horizontal position
// bounded, x <= X_MAX, a pure state constraint of order two. On the boundary arc the control holds the
// bob at rest. Written on a Cartesian formulation with the invariants (projected at the nodes).
template <typename System>
class PendulumBoundedSwingOCP : public PendulumSwingUpOCP<System>
{
public:
  using Base = PendulumSwingUpOCP<System>;
  using typename Base::VectorF;
  using typename Base::MatrixF;
  using typename Base::VectorX;
  using typename Base::MatrixX;
  using Base::N;
  static constexpr Real V0{2.0};    // initial speed (m/s)
  static constexpr Real X_MAX{0.4}; // bound on x (m)

  explicit PendulumBoundedSwingOCP(Real const T) : Base(T) {}

  // At the bottom with speed V0 (and the consistent lambda, if it is a state)
  static VectorF initial_state()
  {
    PendulumParameters const p;
    VectorF x{p.template hanging_at_rest<N>()};
    x(VX) = V0;
    if constexpr (N > LAMBDA) {x(LAMBDA) = p.m*(V0*V0 + p.g*p.L)/(2.0*p.L*p.L);}
    return x;
  }

  // The initial state, and x(T) = 0, vx(T) = -V0, y(T) <= 0 (the radial components are fixed by the
  // invariants, see PendulumSwingUpOCP)
  VectorX boundary_conditions(VectorF const & x_ini, VectorF const & x_end) const override
  {
    VectorX b(N + 3);
    b.head(N) = x_ini - initial_state();
    b(N)      = x_end(X);
    b(N + 1)  = x_end(VX) + V0;
    b(N + 2)  = x_end(Y);
    return b;
  }
  VectorX boundary_conditions_lower() const override
  {
    VectorX lower(VectorX::Zero(N + 3));
    lower(N + 2) = -std::numeric_limits<Real>::infinity();
    return lower;
  }
  VectorX boundary_conditions_upper() const override {return VectorX::Zero(N + 3);}

  Integer state_constraints_number() const override {return 1;}
  VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, x(X));}
  VectorX state_constraints_upper() const override {return VectorX::Constant(1, X_MAX);}
  MatrixX state_constraints_jacobian(VectorF const &, Real) const override
  {
    MatrixX J(MatrixX::Zero(1, N));
    J(0, X) = 1.0;
    return J;
  }
  MatrixF state_constraints_hessian(VectorF const &, Real, VectorX const &) const override {return MatrixF::Zero();}
};

// The same problem in the angle (reduced coordinates on the invariants manifold): the constraint is
// sin(theta) <= X_MAX, whose gradient is the tangential gradient of x.
class AngleBoundedSwingOCP : public PendulumAngleOCP
{
public:
  static constexpr Real V0{2.0}, X_MAX{0.4};

  explicit AngleBoundedSwingOCP(Real const T) : PendulumAngleOCP(T) {}

  VectorX boundary_conditions(VectorF const & x_ini, VectorF const & x_end) const override
  {return VectorX{{x_ini(0), x_ini(1) - V0, x_end(0), x_end(1) + V0}};}

  Integer state_constraints_number() const override {return 1;}
  VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, std::sin(x(0)));}
  VectorX state_constraints_upper() const override {return VectorX::Constant(1, X_MAX);}
  MatrixX state_constraints_jacobian(VectorF const & x, Real) const override {return MatrixX{{std::cos(x(0)), 0.0}};}
  MatrixF state_constraints_hessian(VectorF const & x, Real, VectorX const & l) const override
  {return MatrixF{{-std::sin(x(0))*l(0), 0.0}, {0.0, 0.0}};}
};

// Reduced coordinates xi = (theta, omega) of a Cartesian state on the invariants manifold, where
//   x = chi(xi) = (L sin(theta), -L cos(theta), L omega cos(theta), L omega sin(theta)),
// and the transpose of X = d chi/d xi, which maps a Cartesian costate p to the reduced one X^T p.
// The rows of X^T are orthogonal to those of Jh_x (X^T H^T = 0): the normal parts of p drop.
struct PendulumReducedCoordinates
{
  Real theta, omega;
  Eigen::Matrix<Real, 2, 4> Xt;

  PendulumReducedCoordinates(Eigen::Vector4d const & x, Real const L)
    : theta{std::atan2(x(X), -x(Y))}
  {
    Real const c{std::cos(this->theta)}, s{std::sin(this->theta)};
    this->omega = (x(VX)*c + x(VY)*s)/L;
    this->Xt << L*c, L*s, -L*this->omega*s, L*this->omega*c,
                0.0, 0.0, L*c,              L*s;
  }

  // The Cartesian state of the angle and the rate
  static Eigen::Vector4d cartesian(Vector2 const & xi, Real const L)
  {
    Real const c{std::cos(xi(0))}, s{std::sin(xi(0))};
    return Eigen::Vector4d(L*s, -L*c, L*xi(1)*c, L*xi(1)*s);
  }
};

// Guess for both: theta = (V0 T/pi) sin(pi t/T), a free swing of the right speeds at the ends
struct BoundedSwingGuess
{
  Real T, V0;
  Vector2 angle(Real const t) const {return Vector2(V0*T/M_PI*std::sin(M_PI*t/T), V0*std::cos(M_PI*t/T));}
  Eigen::Vector4d cartesian(Real const t) const {return PendulumReducedCoordinates::cartesian(this->angle(t), 1.0);}
};

TEST(Ipopt, PureStateConstraintWithInvariants) {
  // At a node projected on the invariants h = 0 (H = Jh_x, P the projector onto ker H, G = (H H^T)^{-1}
  // H), the stationarity of the Lagrangian in x_k reads
  //   p(t_k^+) = (I + S_k) p(t_k^-) - Jq^T eta_k - H^T lambda_h,      H p(t_k^-) = 0,
  // so the mass eta_k jumps the tangent costate by its tangential part -P Jq^T eta_k only, while its
  // normal part goes to the multipliers of the invariants,
  //   lambda_h = -G Jq^T eta_k - G (p(t_k^+) - S_k p(t_k^-)),   with G p(t_k^+) = O(h).
  // In the reduced coordinates (theta, omega) of the manifold, x = chi(theta, omega), the costate is
  // X^T p with X = d chi/d(theta, omega), and the constraint acts through the tangential gradient
  // X^T Jq^T = [cos(theta), 0]^T: the masses and the reduced costates are those of the angle ODE. Here
  // the bob touches the bound at the apex of the swing, t = T/2, the node 20 (a touch point, with a
  // single mass of about 34).
  using OCP = PendulumBoundedSwingOCP<PendulumIndex0<2>>;
  using Matrix24 = Eigen::Matrix<Real, 2, 4>;
  using Matrix4  = Eigen::Matrix4d;
  using Vector4  = Eigen::Vector4d;
  Integer const n{40}, S{3}, j{20};
  Real const T{1.0}, h{T/n};
  RadauIIA5Tableau<Real> const tableau;
  BoundedSwingGuess const guess{T, OCP::V0};

  auto const ocp{std::make_shared<OCP>(T)};
  Collocation<Real, 3, 4, 1, 2> nlp(ocp, tableau, n);
  nlp.guess([&guess] (Real t) {return guess.cartesian(t);}, [] (Real) {return Vector1(0.0);});
  IpoptResult const result{ipopt_solve(nlp, quiet_options())};
  ASSERT_TRUE(result.optimal());
  VectorX const & z{nlp.guess()};
  auto const m{nlp.multipliers(z, result.lambda)};

  auto const angle_ocp{std::make_shared<AngleBoundedSwingOCP>(T)};
  Collocation<Real, 3, 2, 1> angle_nlp(angle_ocp, tableau, n);
  angle_nlp.guess([&guess] (Real t) {return guess.angle(t);}, [] (Real) {return Vector1(0.0);});
  IpoptResult const angle_result{ipopt_solve(angle_nlp, quiet_options())};
  ASSERT_TRUE(angle_result.optimal());
  auto const m_angle{angle_nlp.multipliers(angle_nlp.guess(), angle_result.lambda)};
  EXPECT_NEAR(result.objective, angle_result.objective, 1.0e-8*angle_result.objective);

  // The bound is touched at the node j only, where the mass sits; the masses are those of the angle ODE
  Eigen::RowVectorXd const eta{m.state.row(0)};
  EXPECT_NEAR(nlp.x(z, j)(X), OCP::X_MAX, 2.0e-8); // IPOPT relaxes the bounds by 1e-8
  EXPECT_LE(nlp.x_mesh(z).row(X).maxCoeff(), OCP::X_MAX + 2.0e-8);
  EXPECT_TRUE((eta.array() >= -1.0e-10).all());
  EXPECT_GT(eta(j), 30.0);
  EXPECT_LT(eta.sum() - eta(j), 1.0e-8);
  EXPECT_LT((eta - m_angle.state.row(0)).lpNorm<Eigen::Infinity>(), 1.0e-6*eta(j));

  auto const & sys{ocp->system()};
  for (Integer k{1}; k <= n; ++k) {
    SCOPED_TRACE("node " + std::to_string(k));
    Real const t_k{k*h};
    Vector4 const x_k{nlp.x(z, k)};
    Matrix24 const H{sys->Jh_x(x_k, t_k)};
    Matrix24 const G{(H*H.transpose()).inverse()*H};
    Matrix4 const P{Matrix4::Identity() - H.transpose()*G};
    Matrix4 const S_k{sys->Hh_x_x(x_k, t_k, nlp.mu(z, k-1))};
    Vector4 const Jq_eta{ocp->state_constraints_jacobian(x_k, t_k).transpose()*m.state.col(k)};
    Vector4 const p_minus{m.costate.col(k)}, p_plus{m.costate_right.col(k)};
    Eigen::Vector2d const lambda_h{m.invariants.col(k-1)};

    // The left limit is tangent; the right limit is the costate propagated backward by the next
    // interval (or the transversality value at T)
    EXPECT_LT((H*p_minus).norm(), 1.0e-12*p_minus.norm());
    Vector4 p_back;
    if (k < n) {
      Vector1 const u_k{nlp.u(z, k)};
      auto const K_k{nlp.K(z, k)};
      p_back = m.costate.col(k+1);
      for (Integer i{0}; i < S; ++i) {
        Vector4 const x_i{x_k + K_k*tableau.A.row(i).transpose()};
        Real const t_i{t_k + tableau.c(i)*h}, w_i{h*tableau.b(i)};
        p_back += sys->JF_x(x_i, K_k.col(i)/h, u_k, t_i).transpose()*(w_i*m.dynamics.col(k*S + i));
        p_back += w_i*ocp->lagrange_gradient(x_i, u_k, t_i).head<4>();
      }
      EXPECT_LT((G*p_plus).norm(), 50.0*h); // the normal part of the right limit is O(h)
    } else {
      Eigen::MatrixXd const Jb{ocp->boundary_conditions_jacobian(nlp.x(z, 0), x_k)};
      p_back = Jb.rightCols(4).transpose()*result.lambda.segment(nlp.boundary_row(), ocp->boundary_conditions_number());
    }
    EXPECT_LT((p_plus - p_back).norm(), 1.0e-10*p_plus.norm());

    // Tangential and normal parts of the stationarity (the curvature term S_k is O(h^6))
    EXPECT_LT((S_k*p_minus).norm(), 1.0e-6);
    EXPECT_LT((P*(p_plus - p_minus) + P*Jq_eta).norm(), 1.0e-6);
    EXPECT_LT((lambda_h + G*Jq_eta + G*p_plus).norm(), 1.0e-6);

    // Reduced coordinates: X^T p is the costate of the angle ODE (X^T H^T = 0, so the normal parts
    // drop), and it jumps by the tangential gradient cos(theta) eta
    PendulumReducedCoordinates const xi{x_k, 1.0};
    Real const theta{xi.theta};
    Matrix24 const & Xt{xi.Xt};
    EXPECT_LT((Xt*H.transpose()).norm(), 1.0e-12);
    EXPECT_LT((Xt*p_minus - m_angle.costate.col(k)).norm(), 1.0e-6*p_minus.norm());
    EXPECT_LT((Xt*(p_plus - p_minus) + Vector2(std::cos(theta)*eta(k), 0.0)).norm(), 1.0e-6);
    if (k < n) {EXPECT_LT((Xt*p_plus - m_angle.costate_right.col(k)).norm(), 1.0e-6*p_plus.norm());}

    // At the contact node, the normal part of the mass is absorbed by the invariants multipliers,
    // which elsewhere are O(h)
    if (k == j) {
      Vector4 const normal{(Matrix4::Identity() - P)*Jq_eta};
      EXPECT_GT(normal.norm(), 10.0); // 13.6, against |P Jq^T eta| = 31.1
      EXPECT_LT((H.transpose()*lambda_h + normal).norm(), 0.1*normal.norm());
    } else if (k < n) {
      EXPECT_LT(lambda_h.norm(), 50.0*h);
    }
  }
}

// Rest-to-rest transfer of the pendulum from the bottom to the angle THETA_T in time T, with minimum
// control energy and the angular rate bounded, omega <= W_MAX. In Cartesian coordinates the bound is
// on the angular momentum, q = x vy - y vx = L^2 omega <= L^2 W_MAX, a pure state constraint of order
// one (q' contains the control through vx', vy'). The free transfer would peak at omega = 1.5
// THETA_T/T; with W_MAX = 1.2 the rate is held at the bound on a boundary arc, t in [0.2515, 0.7794],
// where the control balances gravity, u = m g tan(theta). Written on a Cartesian formulation with the
// invariants (projected at the nodes).
template <typename System>
class PendulumRateBoundedOCP : public PendulumSwingUpOCP<System>
{
public:
  using Base = PendulumSwingUpOCP<System>;
  using typename Base::VectorF;
  using typename Base::MatrixF;
  using typename Base::VectorX;
  using typename Base::MatrixX;
  using Base::N;
  static constexpr Real THETA_T{1.0}; // final angle (rad)
  static constexpr Real W_MAX{1.2};   // bound on the angular rate (rad/s)

  explicit PendulumRateBoundedOCP(Real const T) : Base(T) {}

  // Hanging at rest, and x(T) = L sin(THETA_T), vx(T) = 0, y(T) <= 0 (the radial components are fixed
  // by the invariants, see PendulumSwingUpOCP; the Jacobian is that of the base class)
  VectorX boundary_conditions(VectorF const & x_ini, VectorF const & x_end) const override
  {
    PendulumParameters const p;
    VectorX b(N + 3);
    b.head(N) = x_ini - p.template hanging_at_rest<N>();
    b(N)      = x_end(X) - p.L*std::sin(THETA_T);
    b(N + 1)  = x_end(VX);
    b(N + 2)  = x_end(Y);
    return b;
  }
  VectorX boundary_conditions_lower() const override
  {
    VectorX lower(VectorX::Zero(N + 3));
    lower(N + 2) = -std::numeric_limits<Real>::infinity();
    return lower;
  }
  VectorX boundary_conditions_upper() const override {return VectorX::Zero(N + 3);}

  Integer state_constraints_number() const override {return 1;}
  VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, x(X)*x(VY) - x(Y)*x(VX));}
  VectorX state_constraints_upper() const override
  {
    PendulumParameters const p;
    return VectorX::Constant(1, p.L*p.L*W_MAX);
  }
  MatrixX state_constraints_jacobian(VectorF const & x, Real) const override
  {
    MatrixX J(MatrixX::Zero(1, N));
    J(0, X)  =  x(VY);
    J(0, Y)  = -x(VX);
    J(0, VX) = -x(Y);
    J(0, VY) =  x(X);
    return J;
  }
  MatrixF state_constraints_hessian(VectorF const &, Real, VectorX const & l) const override
  {
    MatrixF H(MatrixF::Zero());
    H(X, VY) = H(VY, X) =  l(0);
    H(Y, VX) = H(VX, Y) = -l(0);
    return H;
  }
};

// The same problem in the angle: the constraint is omega <= W_MAX. On the manifold the Cartesian
// constraint is q(chi(xi)) = L^2 omega, so its masses are those of the angle ODE divided by L^2.
class AngleRateBoundedOCP : public PendulumAngleOCP
{
public:
  static constexpr Real THETA_T{1.0}, W_MAX{1.2};

  explicit AngleRateBoundedOCP(Real const T) : PendulumAngleOCP(T) {}

  VectorX boundary_conditions(VectorF const & x_ini, VectorF const & x_end) const override
  {return VectorX{{x_ini(0), x_ini(1), x_end(0) - THETA_T, x_end(1)}};}

  Integer state_constraints_number() const override {return 1;}
  VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, x(1));}
  VectorX state_constraints_upper() const override {return VectorX::Constant(1, W_MAX);}
  MatrixX state_constraints_jacobian(VectorF const &, Real) const override {return MatrixX{{0.0, 1.0}};}
  MatrixF state_constraints_hessian(VectorF const &, Real, VectorX const &) const override {return MatrixF::Zero();}
};

TEST(Ipopt, PureStateConstraintArcWithInvariants) {
  // A pure state constraint active on a boundary arc of positive length, at projected nodes. The
  // constraint omega <= W_MAX is of order one and the Hamiltonian H = u^2/2 + p^T f is regular, so the
  // measure of the continuous problem has no atoms: the costate is continuous, also at the junctions,
  // and on the arc the measure has a density rho >= 0 (which may jump at the junctions, with the
  // derivative of the control). In the angle, from u = -p_omega cos(theta)/(m L) and the arc conditions
  // omega = W_MAX, u = m g tan(theta),
  //   p_omega = -m^2 g L sin(theta)/cos(theta)^2,   rho = -p_theta - p_omega',
  //   p_omega' = -m^2 g L W_MAX (1 + sin(theta)^2)/cos(theta)^3.
  // The transcription imposes q at the nodes, so the measure is represented by masses eta_k: about
  // h rho(t_k) at the nodes inside the arc (node k stands for [t_k - h/2, t_k + h/2]), a fraction of it
  // at the two nodes where the arc starts and ends, and none elsewhere. Each mass jumps the costate by
  // O(h), and the identities of the projection hold at every node of the arc: H p(t_k^-) = 0, the
  // tangential jump P (p^+ - p^-) = -P Jq^T eta + P S p^-, and lambda_h = -G Jq^T eta - G (p^+ - S p^-).
  // Unlike at an atom, on the arc -G Jq^T eta is O(h), as the remainder -G p^+: the invariants
  // multipliers are O(h) everywhere, and they switch on -G Jq^T eta at the junctions while the
  // remainder is continuous through them. Reference values of the continuous problem (the angle ODE
  // with 1280 intervals): J = 17.91015, junctions 0.25146 and 0.77937, total mass L^2 int rho = 38.278.
  using OCP = PendulumRateBoundedOCP<PendulumIndex0<2>>;
  using Matrix24 = Eigen::Matrix<Real, 2, 4>;
  using Matrix4  = Eigen::Matrix4d;
  using Vector4  = Eigen::Vector4d;
  Integer const n{40};
  Real const T{1.0}, h{T/n}, W{OCP::W_MAX};
  PendulumParameters const par;
  Real const L2{par.L*par.L};
  RadauIIA5Tableau<Real> const tableau;

  // Guess for both: theta = THETA_T (3 s^2 - 2 s^3), s = t/T, which violates the bound (peak 1.5)
  auto const angle_guess = [T] (Real const t) {
    Real const s{t/T};
    return Vector2(OCP::THETA_T*(3.0 - 2.0*s)*s*s, OCP::THETA_T*6.0*(1.0 - s)*s/T);
  };

  auto const ocp{std::make_shared<OCP>(T)};
  Collocation<Real, 3, 4, 1, 2> nlp(ocp, tableau, n);
  nlp.guess([&] (Real t) {return PendulumReducedCoordinates::cartesian(angle_guess(t), par.L);}, [] (Real) {return Vector1(0.0);});
  IpoptResult const result{ipopt_solve(nlp, quiet_options())};
  ASSERT_TRUE(result.optimal());
  VectorX const & z{nlp.guess()};
  auto const m{nlp.multipliers(z, result.lambda)};

  auto const angle_ocp{std::make_shared<AngleRateBoundedOCP>(T)};
  Collocation<Real, 3, 2, 1> angle_nlp(angle_ocp, tableau, n);
  angle_nlp.guess(angle_guess, [] (Real) {return Vector1(0.0);});
  IpoptResult const angle_result{ipopt_solve(angle_nlp, quiet_options())};
  ASSERT_TRUE(angle_result.optimal());
  auto const m_angle{angle_nlp.multipliers(angle_nlp.guess(), angle_result.lambda)};
  EXPECT_NEAR(result.objective, angle_result.objective, 1.0e-8*angle_result.objective);
  EXPECT_NEAR(result.objective, 17.91015, 1.0e-3); // 17.91047

  // The arc: the nodes with a mass are consecutive, there the rate is at the bound, elsewhere it is
  // below; the masses are those of the angle ODE, with the factor L^2 of the chain rule
  Eigen::RowVectorXd const eta{m.state.row(0)};
  Integer k_in{-1}, k_out{-1};
  for (Integer k{0}; k <= n; ++k) {
    if (eta(k) > 1.0e-6) {
      if (k_in < 0) {k_in = k;}
      k_out = k;
    }
  }
  ASSERT_GT(k_in, 0);
  EXPECT_GE(k_out - k_in, 15); // nodes 10 to 31
  EXPECT_LT(k_out, n);
  for (Integer k{0}; k <= n; ++k) {
    SCOPED_TRACE("node " + std::to_string(k));
    Real const q_k{ocp->state_constraints(nlp.x(z, k), k*h)(0)};
    if (k >= k_in && k <= k_out) {
      EXPECT_NEAR(q_k, L2*W, 2.0e-8); // IPOPT relaxes the bounds by 1e-8
      EXPECT_GT(eta(k), 0.1);
    } else {
      EXPECT_LT(q_k, L2*W - 5.0e-3); // 0.0125 at the nodes next to the arc
      EXPECT_LT(std::abs(eta(k)), 1.0e-8);
    }
    EXPECT_LT(std::abs(L2*eta(k) - m_angle.state(0, k)), 1.0e-6*eta.maxCoeff());
  }

  // Along the arc: the masses are h rho, with rho from the costate by the arc conditions (to 0.2%, the
  // O(h) of the sides of the node); at the junction nodes they are a fraction of it, which locates the
  // junctions inside their cells. There are no atoms. The rate costate p_omega jumps by L^2 eta_k at
  // each node (its two sides are O(h) apart), and the mean of the sides follows the arc condition.
  auto const & sys{ocp->system()};
  auto const density = [&] (Integer const k) {
    PendulumReducedCoordinates const xi{nlp.x(z, k), par.L};
    Real const c{std::cos(xi.theta)}, s{std::sin(xi.theta)};
    Real const p_omega_dot{-par.m*par.m*par.g*par.L*W*(1.0 + s*s)/(c*c*c)};
    return -(xi.Xt*m.costate.col(k))(0) - p_omega_dot;
  };
  for (Integer k{k_in}; k <= k_out; ++k) {
    SCOPED_TRACE("node " + std::to_string(k));
    Real const rho{density(k)};
    EXPECT_GT(rho, 40.0); // 44 to 135
    if (k == k_in || k == k_out) {
      EXPECT_LT(L2*eta(k), 1.01*h*rho);
    } else {
      EXPECT_NEAR(L2*eta(k)/h, rho, 5.0e-3*rho);
      PendulumReducedCoordinates const xi{nlp.x(z, k), par.L};
      Real const c{std::cos(xi.theta)}, s{std::sin(xi.theta)};
      Real const p_omega{(xi.Xt*(m.costate.col(k) + m.costate_right.col(k)))(1)/2.0};
      Real const p_omega_arc{-par.m*par.m*par.g*par.L*s/(c*c)};
      EXPECT_NEAR(p_omega, p_omega_arc, 5.0e-3*std::abs(p_omega_arc)); // 0.15% to 0.2%
    }
  }
  Real const t_in{k_in*h + h/2.0 - L2*eta(k_in)/density(k_in)};
  Real const t_out{k_out*h - h/2.0 + L2*eta(k_out)/density(k_out)};
  std::cout << "Arc: nodes " << k_in << " to " << k_out << ", junctions " << t_in << " and " << t_out
    << ", total mass " << L2*eta.sum() << std::endl;
  EXPECT_NEAR(t_in, 0.25146, 2.0e-3);
  EXPECT_NEAR(t_out, 0.77937, 2.0e-3);
  EXPECT_NEAR(L2*eta.sum(), 38.278, 0.3); // 38.454, the error of the junction cells

  // The projection identities at every node, and the reduced costates against the angle ODE
  Vector2 r_in[2], r_out[2], gq_in[2], gq_out[2];
  for (Integer k{1}; k <= n; ++k) {
    SCOPED_TRACE("node " + std::to_string(k));
    Real const t_k{k*h};
    Vector4 const x_k{nlp.x(z, k)};
    Matrix24 const H{sys->Jh_x(x_k, t_k)};
    Matrix24 const G{(H*H.transpose()).inverse()*H};
    Matrix4 const P{Matrix4::Identity() - H.transpose()*G};
    Matrix4 const S_k{sys->Hh_x_x(x_k, t_k, nlp.mu(z, k-1))};
    Vector4 const Jq_eta{ocp->state_constraints_jacobian(x_k, t_k).transpose()*m.state.col(k)};
    Vector4 const p_minus{m.costate.col(k)}, p_plus{m.costate_right.col(k)};
    Vector2 const lambda_h{m.invariants.col(k-1)};

    EXPECT_LT((H*p_minus).norm(), 1.0e-12*p_minus.norm());
    EXPECT_LT((S_k*p_minus).norm(), 1.0e-6);
    EXPECT_LT((P*(p_plus - p_minus) + P*Jq_eta - P*S_k*p_minus).norm(), 1.0e-10);
    EXPECT_LT((lambda_h + G*Jq_eta + G*(p_plus - S_k*p_minus)).norm(), 1.0e-10);

    // The reduced costates on both sides of the node, and the jump by the tangential gradient of q,
    // X^T Jq^T = (0, L^2)
    PendulumReducedCoordinates const xi{x_k, par.L};
    EXPECT_LT((xi.Xt*p_minus - m_angle.costate.col(k)).norm(), 1.0e-6*p_minus.norm());
    if (k < n) {EXPECT_LT((xi.Xt*p_plus - m_angle.costate_right.col(k)).norm(), 1.0e-6*p_plus.norm());}
    EXPECT_LT((xi.Xt*(p_plus - p_minus) + Vector2(0.0, L2*eta(k))).norm(), 1.0e-6);

    // The invariants multipliers: the normal part of the masses -G Jq^T eta and the remainder
    // -G (p^+ - S p^-) are both O(h), on the arc and off it (the remainder up to 815 h, near T), and on
    // the arc the remainder is of the size of the normal part: lambda_h is not dominated by it
    Vector2 const normal{-G*Jq_eta}, remainder{lambda_h - normal};
    if (k < n) {
      EXPECT_LT(normal.norm(), 100.0*h);     // 74 h
      EXPECT_LT(remainder.norm(), 1200.0*h); // 815 h
      if (k >= k_in && k <= k_out) {EXPECT_GT(remainder.norm(), 0.5*normal.norm());} // 0.9 to 2.5
    }
    for (Integer const side : {0, 1}) {
      if (k == k_in - 1 + 2*side) {r_in[side] = remainder; gq_in[side] = normal;}
      if (k == k_out - 1 + 2*side) {r_out[side] = remainder; gq_out[side] = normal;}
    }
  }

  // Through each junction, -G Jq^T eta switches on (or off), while the remainder is continuous
  std::cout << "Junction in: normal jump " << (gq_in[1] - gq_in[0]).norm() << ", remainder jump " << (r_in[1] - r_in[0]).norm()
    << "; out: normal jump " << (gq_out[1] - gq_out[0]).norm() << ", remainder jump " << (r_out[1] - r_out[0]).norm() << std::endl;
  EXPECT_LT((r_in[1] - r_in[0]).norm(), 0.3*(gq_in[1] - gq_in[0]).norm());   // 0.048 against 0.680
  EXPECT_LT((r_out[1] - r_out[0]).norm(), 0.3*(gq_out[1] - gq_out[0]).norm()); // 0.330 against 1.851
}

/*\
 |  Static parameters
\*/

TEST(Ipopt, MinimumTimeByTimeScaling) {
  // Free final time T = p by the time scaling t = p tau, tau in [0, 1]: the minimum-time rest-to-rest
  // double integrator, |u| <= 1, has T* = 2 and the bang-bang control u = 1 on tau < 1/2, -1 after.
  // With an even number of intervals the switch is a node, and the piecewise-quadratic states are
  // integrated exactly: T and the controls are exact up to the tolerance of the solver.
  Integer const n{20};
  // IPOPT relaxes the bounds by 1e-8 (and T* by as much): not here, to check the exactness
  IpoptOptions options{quiet_options()};
  options.numerics["bound_relax_factor"] = 0.0;
  auto const ocp{std::make_shared<MinimumTimeOCP>()};
  Collocation<Real, 3, 2, 1, 0, 1> nlp(ocp, RadauIIA5Tableau<Real>(), n);
  nlp.guess([] (Real t) {return Vector2(t, 1.0);}, [] (Real) {return Vector1(0.0);}, Vector1(1.5));
  IpoptResult const result{ipopt_solve(nlp, options)};
  ASSERT_TRUE(result.optimal());
  VectorX const & z{nlp.guess()};
  Real const T{nlp.p(z)(0)};
  std::cout << "Minimum time: T = " << std::setprecision(16) << T << ", error " << std::abs(T - 2.0) << std::endl;
  EXPECT_NEAR(T, 2.0, 1.0e-9);
  EXPECT_NEAR(result.objective, 2.0, 1.0e-9);
  Real u_error{0.0};
  for (Integer k{0}; k < n; ++k) {u_error = std::max(u_error, std::abs(nlp.u(z, k)(0) - (k < n/2 ? 1.0 : -1.0)));}
  std::cout << "Minimum time: max control error " << u_error << std::endl;
  EXPECT_LT(u_error, 1.0e-7);
  for (Integer k{0}; k <= n; ++k) { // x0 = (T tau)^2/2 on the first half, symmetric on the second
    Real const tau{Real(k)/n}, s{tau <= 0.5 ? 2.0*tau*tau : 1.0 - 2.0*(1.0 - tau)*(1.0 - tau)};
    EXPECT_NEAR(nlp.x(z, k)(0), s, 1.0e-8) << "node " << k;
  }

  // The same with the parameter scaled by its nominal magnitude
  auto const scaled{std::make_shared<MinimumTimeOCP>()};
  scaled->nominal(Vector2::Ones(), Vector1::Ones(), Vector1(4.0));
  Collocation<Real, 3, 2, 1, 0, 1> nlp_scaled(scaled, RadauIIA5Tableau<Real>(), n);
  nlp_scaled.enable_scaling();
  ASSERT_TRUE(nlp_scaled.scaled());
  nlp_scaled.guess([] (Real t) {return Vector2(t, 1.0);}, [] (Real) {return Vector1(0.0);}, Vector1(1.5));
  ASSERT_TRUE(ipopt_solve(nlp_scaled, options).optimal());
  EXPECT_NEAR(nlp_scaled.p(nlp_scaled.guess())(0), 2.0, 1.0e-9);
}

TEST(Ipopt, ParameterStationarity) {
  // The stationarity of the Lagrangian in the parameters, with the multipliers read as those of the
  // optimal control problem (Huber, Gerdts and Bertolazzi, 2018): the densities of the dynamics and
  // of the mixed constraint g (at the stage points) are weighted by h_k b_i, the masses of the pure
  // state constraint q (at the nodes) and the multipliers of the boundary conditions enter as they
  // are,
  //   d_p(phi + nu^T b) + sum_{k,i} h_k b_i (d_p L + d_p F^T mu + d_p g^T mu_g) + sum_k d_p q^T eta_k = 0.
  // It holds to the tolerance of the solver, with no other factor of the step, on two meshes, and
  // every term is of order one: the three scales are consistent.
  RadauIIA5Tableau<Real> const tableau;
  auto const ocp{std::make_shared<DragDesignOCP>()};
  for (Integer const n : {20, 40}) {
    SCOPED_TRACE("intervals " + std::to_string(n));
    Collocation<Real, 3, 2, 1, 0, 1> nlp(ocp, tableau, n);
    nlp.enable_stage_path(true, false);
    nlp.guess([] (Real t) {return Vector2(0.8*t, 0.8);}, [] (Real) {return Vector1(0.0);}, Vector1(1.0));
    IpoptResult const result{ipopt_solve(nlp, quiet_options())};
    ASSERT_TRUE(result.optimal());
    VectorX const & z{nlp.guess()};
    auto const m{nlp.multipliers(result)};
    Vector1 const p{nlp.p(z)};
    Real const h{1.0/n};

    // Both constraints active somewhere: the acceleration bound at the start, the speed on an arc
    EXPECT_GT(m.path_stages.maxCoeff(), 1.0);
    EXPECT_GT(m.state.maxCoeff(), 1.0e-2);
    EXPECT_NEAR(m.parameters(0), 0.0, 1.0e-8); // no bounds on p

    // The terms of the stationarity in p (the last column of the parametric derivatives)
    VectorX const g_phi{ocp->parametric_mayer_gradient(nlp.x(z, 0), nlp.x(z, n), p)};
    VectorX const g_b{ocp->parametric_boundary_conditions_jacobian(nlp.x(z, 0), nlp.x(z, n), p).rightCols<1>().transpose()*m.boundary};
    Real const boundary{g_phi(4) + g_b(0)};
    Real lagrange{0.0}, dynamics{0.0}, mixed{0.0}, pure{0.0};
    for (Integer k{0}; k < n; ++k) {
      Vector2 const x_k{nlp.x(z, k)};
      Vector1 const u_k{nlp.u(z, k)};
      auto const K_k{nlp.K(z, k)};
      for (Integer i{0}; i < 3; ++i) {
        Vector2 const x_i{x_k + K_k*tableau.A.row(i).transpose()};
        Real const t_i{(k + tableau.c(i))*h}, w{h*tableau.b(i)};
        lagrange += w*ocp->parametric_lagrange_gradient(x_i, u_k, p, t_i)(3);
        dynamics += w*ocp->parametric_dae_jacobian(x_i, K_k.col(i)/h, u_k, p, t_i).col(5).dot(m.dynamics.col(k*3 + i));
        mixed    += w*ocp->parametric_path_constraints_jacobian(x_i, u_k, p, t_i)(0, 3)*m.path_stages(0, k*3 + i);
      }
    }
    for (Integer k{0}; k <= n; ++k) {
      pure += ocp->parametric_state_constraints_jacobian(nlp.x(z, k), p, k*h)(0, 2)*m.state(0, k);
    }
    Real const residual{boundary + lagrange + dynamics + mixed + pure};
    std::cout << "Parameter stationarity (n = " << n << ", p = " << p(0) << "): boundary " << boundary
      << ", Lagrange " << lagrange << ", dynamics " << dynamics << ", mixed " << mixed << ", pure " << pure
      << ", residual " << residual << std::endl;
    for (Real const term : {boundary, lagrange, dynamics, mixed, pure}) {EXPECT_GT(std::abs(term), 5.0e-2);}
    EXPECT_LT(std::abs(residual), 1.0e-9);
  }
}

int main(int argc, char **argv) {
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

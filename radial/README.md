# Two thresholds in the Clockfield vortex

Exploratory calculation, 13 December 2026. Run python audit.py and python large.py with NumPy and SciPy. Outputs are included. vortex.py is the original vortex_clockfield.py from https://github.com/anttiluode/ClockfieldRedux . Only its radial routines are used. No new full 2D evolution is claimed.

## Prediction

Work in the undamped winding-one amplitude sector. Write b=f², B=μ²/λ, t=τB, F(b)=(1+τb)(μ²−λb). The static equation is

    f'' + f'/r − f/r² + F(f²) f = 0.

Matching the leading far-field terms gives F=1/r²+O(r⁻⁴), hence B−b=1/[λ(1+t)r²]+O(r⁻⁴). At the vacuum edge ω²=2μ²/(1+t)⁴ the radial perturbation satisfies

    −u'' − u'/r + V u = 0
    V = 1/r² − F − 2b F' − ω²(1+τb)⁵.

The first two terms cancel to leading order. The other terms contribute inverse-square coefficients −2(1+3t)/(1+t) and 10t/(1+t). Thus

    V = C/r² + O(r⁻⁴),    C=(4t−2)/(1+t).

Using x=log r gives u_xx ≈ C u. For negative C the threshold solution has infinitely many zeros at asymptotic radius ratio exp(π/√(−C)). This indicates an accumulating radial spectrum by oscillation theory. For positive C the exterior solutions instead approach powers r^(±√C). The tail stops generating the tower at τ=λ/(2μ²)=0.19642857. At equality the leading solutions are constant and log r. This criterion does not determine the last bound state.

## Numerical checks

For τ=0.05 the last two observed threshold nodes have ratio 822.692/53.568=15.358, versus 15.360 predicted. At τ=0 the known global-vortex tower is a baseline. See Blanco-Pillado et al., https://arxiv.org/abs/2107.02215 . Priority for the modified model is unassessed.

Above the tail transition, shoot at the vacuum edge from the regular origin. Match the decaying exterior branch using r u' + √C u = 0 at half the box radius. This removes the growing term to leading order. Varying the matching radius and mesh gives an estimated final crossing near τ=0.20596. The matched threshold solution itself need not be normalizable. The search bracket is local and does not exclude other regimes.

Direct finite-box eigenvalues check the sign on either side. At τ=0.205 the lowest frequency ratio moves from above one at R=1024 to below one at R=4096 and 8192. At 0.21 it approaches one from above. These tiny shifts are numerically delicate. The larger boxes use dr=0.05. See results.txt for the finer mesh comparisons and large.txt for the extension. A weak extended mode need not supply a useful local clock. Damping, nonradial leakage and nonlinear lifetime remain open.

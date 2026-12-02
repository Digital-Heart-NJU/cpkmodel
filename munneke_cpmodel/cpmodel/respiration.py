"""Four-compartment airway/chest-wall mechanics, Albanese2016 (4)-(5), (A30)-(A41).

Reference mechanics module; default coupled runs replay the frozen 5-s breathing cycle.
Gas volumes L, flows L/s, pressures cmH2O; drive pressures convert to mmHg.
Gauge pressures relative to atmosphere; negative muscle pressure inspires; no gas exchange/reverse coupling.
"""
from dataclasses import dataclass
from math import exp
import numpy as np
CMH2O_TO_MMHG = 0.73555924

@dataclass(frozen=True)
class MechanicsParameters:
    """Albanese2016 Table 3 mechanics constants; airway compartments run upstream to alveoli.
    R is cmH2O*s/L, C L/cmH2O, Vu L; no runtime recalibration.
    """
    resistance_cmh2o_s_l: tuple = (1.021, 0.3369, 0.3063, 0.0817)
    compliance_l_cmh2o: tuple = (0.00127, 0.00238, 0.0131, 0.2)
    unstressed_volume_l: tuple = (0.0344, 0.00663, 0.0187, 1.263)
    chest_wall_compliance_l_cmh2o: float = 0.2445
    pleural_end_expiratory_cmh2o: float = -5.0
ALBANESE_2016 = MechanicsParameters()


def compute_quiet_breathing_muscle_pressure(time_s, breaths_per_minute=12.0, minimum_cmh2o=-5.0):
    """Generate quiet-breathing muscle pressure [cmH2O] from the original piecewise law."""
    period = 60.0 / breaths_per_minute
    t = time_s % period
    expiration = period / 1.6
    inspiration = period - expiration
    if t <= inspiration:
        return minimum_cmh2o * t * (period - t) / (inspiration * expiration)
    tau = expiration / 5.0
    end = exp(-expiration / tau)
    return minimum_cmh2o * (exp(-(t - inspiration) / tau) - end) / (1.0 - end)


def create_end_expiratory_state(parameters=ALBANESE_2016):
    """End-expiratory five-state vector [L] at zero opening/muscle pressure; chest-wall delta is zero."""
    # End-expiratory state: zero airway pressure, intrathoracic recoil offsets Ppl.
    p_pl = parameters.pleural_end_expiratory_cmh2o
    volumes = np.asarray(parameters.unstressed_volume_l) - np.array([0,
        p_pl,
        p_pl,
        p_pl]) * parameters.compliance_l_cmh2o
    return np.r_[volumes, 0.0]


def evaluate_respiratory_mechanics(state,
    airway_opening_cmh2o,
    muscle_cmh2o,
    parameters=ALBANESE_2016):
    """Return respiratory (five derivatives L/s, four pressures cmH2O, pleural cmH2O, four flows L/s).
    state[:4] contains four gas volumes L; state[4] is chest-wall volume change L; gauge pressures.
    """
    state = np.asarray(state, dtype=float)
    # Ppl=baseline+chest-wall recoil+muscle pressure; count once at cardiac coupling.
    p_pl = (
        parameters.pleural_end_expiratory_cmh2o
        + state[4]
        / parameters.chest_wall_compliance_l_cmh2o
        + muscle_cmh2o
    )
    pressure = (state[:4] - parameters.unstressed_volume_l) / parameters.compliance_l_cmh2o
    pressure[1:] += p_pl
    flow = -np.diff(np.r_[airway_opening_cmh2o, pressure]) / parameters.resistance_cmh2o_s_l
    # First four are gas-compartment balances; fifth uses second-segment flow for chest-wall delta.
    derivative = np.r_[flow[:-1] - flow[1:], flow[-1], flow[1]]
    return (derivative, pressure, p_pl, flow)


def solve_respiratory_drive(duration_s, *, airway_at, muscle_at, parameters=ALBANESE_2016):
    """Solve independent respiratory mechanics with Radau and return a time-sampling callable.
    airway_at/muscle_at map seconds to cmH2O; returned callable emits Ppl/PA[mmHg], VA[L].
    """
    from scipy.integrate import solve_ivp

    def respiratory_derivative_adapter(time_s, state):
        """Adapt respiratory derivatives to the (time,state) interface required by SciPy solve_ivp."""
        return evaluate_respiratory_mechanics(state,
            airway_at(time_s),
            muscle_at(time_s),
            parameters)[0]
    solution = solve_ivp(respiratory_derivative_adapter,
        (0.0, duration_s),
        create_end_expiratory_state(parameters),
        method='Radau',
        rtol=1e-09,
        atol=1e-11,
        dense_output=True)
    if not solution.success:
        raise RuntimeError(solution.message)

    def sample_solved_respiratory_drive(time_s):
        """Sample the solved respiratory trajectory and convert pressure units; no reintegration."""
        state = solution.sol(time_s)
        _, pressure, p_pl, _ = evaluate_respiratory_mechanics(state,
            airway_at(time_s),
            muscle_at(time_s),
            parameters)
        return (p_pl * CMH2O_TO_MMHG, pressure[-1] * CMH2O_TO_MMHG, state[3])
    return sample_solved_respiratory_drive
# Compatibility aliases; active code uses the descriptive names above.
quiet_muscle_pressure = compute_quiet_breathing_muscle_pressure
end_expiratory_state = create_end_expiratory_state
evaluate = evaluate_respiratory_mechanics
solve_drive = solve_respiratory_drive

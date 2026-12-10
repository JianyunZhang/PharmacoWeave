"""Direct-effect and sigmoid Emax model specifications with tested equations."""

from pharmacoweave.core.modeling import ErrorModel, ModelSpec

DIRECT_EMAX = ModelSpec(
    model_id="direct_emax_hill1",
    model_type="direct_emax",
    equations_ref="E = E0 + Emax * C / (EC50 + C)",
    parameters=["E0", "Emax", "EC50", "hill"],
    error_model=ErrorModel.ADDITIVE,
    assumptions=[
        "The baseline E0 is fixed and is not estimated.",
        "The Hill coefficient is fixed at 1.",
        "Each effect is paired with an explicit positive concentration.",
        "AUC and Cmax are not substituted for that concentration.",
        "No lag and no indirect response are estimated.",
    ],
    question_of_interest=(
        "What Emax and EC50 does a direct concentration-effect curve support when E0 and hill are fixed?"
    ),
    context_of_use=(
        "Research-use direct-effect Emax for a simple concentration-effect curve. "
        "Not a dosing recommendation and not a regulatory validation."
    ),
    estimation_implemented=True,
)

SIGMOID_EMAX = ModelSpec(
    model_id="sigmoid_emax",
    model_type="sigmoid_emax",
    equations_ref="E = E0 + Emax * C^hill / (EC50^hill + C^hill)",
    parameters=["E0", "Emax", "EC50", "hill"],
    error_model=ErrorModel.ADDITIVE,
    assumptions=[
        "The baseline E0 is fixed and is not estimated.",
        "The Hill coefficient is positive and requires observations across the transition zone.",
        "Each effect is paired with an explicit positive concentration.",
        "AUC and Cmax are not substituted for that concentration.",
        "No lag and no indirect response are estimated.",
    ],
    question_of_interest=(
        "What Emax, EC50, and Hill coefficient does a direct concentration-effect curve support when E0 is fixed?"
    ),
    context_of_use=(
        "Research-use sigmoid direct-effect Emax for concentration-response curves with transition support. "
        "Not a dosing recommendation and not a regulatory validation."
    ),
    estimation_implemented=True,
)

EFFECT_COMPARTMENT_LINK = ModelSpec(
    model_id="effect_compartment_iv_bolus_emax",
    model_type="effect_compartment_emax",
    equations_ref=(
        "dCe/dt = ke0*(C(t) - Ce(t)); C(t) = (Dose/V)*exp(-(CL/V)*t); "
        "E(t) = E0 + Emax * Ce(t)^hill / (EC50^hill + Ce(t)^hill)"
    ),
    parameters=["E0", "ke0", "Emax", "EC50", "hill"],
    error_model=ErrorModel.ADDITIVE,
    assumptions=[
        "Plasma concentration is fixed to the supplied one-compartment IV bolus Dose, CL, and V.",
        "Effect-site equilibration follows first-order ke0 with Ce(0) = 0.",
        "Baseline E0 and Hill coefficient are fixed inputs; ke0, Emax, and EC50 are estimated jointly.",
        "Identifying ke0 requires post-dose observations covering both the ascending hysteresis limb and washout.",
        "Predicted plasma and effect-site concentrations stay predicted and never become observed concentrations.",
    ],
    question_of_interest=(
        "What effect-site equilibration rate ke0, Emax, and EC50 explain an observed PK-PD hysteresis curve "
        "under fixed one-compartment IV bolus PK parameters?"
    ),
    context_of_use=(
        "Research-use effect-compartment link estimation for one-compartment IV bolus hysteresis curves. "
        "Not a dosing recommendation and not a regulatory validation."
    ),
    estimation_implemented=True,
)

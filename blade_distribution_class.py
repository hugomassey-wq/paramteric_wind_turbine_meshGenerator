import numpy as np
import math



#  BLADE DISTRIBUTION CONFIGURATION


# Create a new data type for blade distributions

class BladeDistribution:
    """
    Captures chord and twist distributions for a blade design.
    
    Distributions are defined at key spanwise sections and interpolated
    to any intermediate position. 
    
    Allows any blade profile to be generated
    """

    # Constructor for new object
    
    def __init__(self, span_frac, chord_frac, twist_deg,
                 root_cylinder_frac=0.09, name="Custom"):
        """
        Args:
            span_frac: array - normalized span (0=root, 1=tip)
            chord_frac: array, chord as fraction of max chord at each station
            twist_deg: array, twist angle (degrees) at each station
            root_cylinder_frac: fraction of span to keep as circles (e.g., 0.09 = 9%)
            name: descriptive label for logging
        """
        self.span_frac = np.asarray(span_frac, dtype=float) #span data
        self.chord_frac = np.asarray(chord_frac, dtype=float) #chord data
        self.twist_deg = np.asarray(twist_deg, dtype=float)   #twist data
        self.root_cylinder_frac = root_cylinder_frac
        self.name = name


        # Enforce same number of data points for each parameter
        assert len(self.span_frac) == len(self.chord_frac) == len(self.twist_deg), \
            "span_frac, chord_frac, twist_deg arrays must have same length" 
    
    def chord_at_span(self, span_frac):
        """Interpolate chord fraction at given span positions"""
        return np.interp(span_frac, self.span_frac, self.chord_frac)
    
    def twist_at_span(self, span_frac):
        """Interpolate twist angle at given span positions"""
        return np.interp(span_frac, self.span_frac, self.twist_deg)


    # Calculate how many spanwise section should be circles (rather than KT airfoils)
    def num_root_cylinders(self, n_sections):
        """Number of sections to keep as circles"""
        return max(1, int(self.root_cylinder_frac * n_sections))

    def __repr__(self):
        return f"BladeDistribution('{self.name}')"


# Pre-defined blade distribution for the NREL 5MW turbine based on published data
NREL_5MW = BladeDistribution(
    span_frac=[0.00, 0.08, 0.22, 0.45, 0.75, 1.00],
    chord_frac=[0.76, 0.88, 1.00, 0.81, 0.56, 0.31],
    twist_deg=[13.3, 13.3, 11.5, 6.5, 2.3, 0.1],
    root_cylinder_frac=0.09,
    name="NREL 5MW"
)

# Alternative linear distrbution
SIMPLE_LINEAR = BladeDistribution(
    span_frac=[0.0, 1.0],
    chord_frac=[1.0, 0.4],
    twist_deg=[15.0, 0.0],
    root_cylinder_frac=0.10,
    name="Linear distribution"
)
"""The head model of a MARS/LLB run: the same interface as vampire.Hamr, rebuilt from the run's own record.

VAMPIRE's head is a reconstruction: the model marches the head from the bit geometry and timing. MARS writes
its drive straight down, one trajectory row per output frame: where the laser and the field applied to the
grains were, and how strong the field was. So a MARS head is the recorded trajectory: the head position and
the field come from it, and the laser temperature is the same gaussian VAMPIRE's model uses, evaluated at the
recorded laser centre (a pooled fit of the run's own grain temperatures reproduces the gaussian to under a
kelvin: same FWHM, same peak, no lag, no cooling trail).

MarsHead therefore serves every method the shared write analysis and jitter code call on a Hamr (head,
field, temperature, in_field_box, track_of, track_centre, freeze_lag, laser_tracks) so that pipeline runs on a
MARS bundle unchanged. The parameters come from the run's hamr dict (the cfg values: temperatures, FWHM,
track geometry, sequence); the trajectory columns are the recorded arrays.
"""
import numpy as np

from . import vampire as vp


class MarsHead:
    """Standard Hamr interface over a recorded writer_trajectory (see the module docstring).

    params: the run's "hamr" dict (a Hamr's parameter set, as stored in the manifest).
    traj: a dict of recorded trajectory column name -> one array per row (all of the bundle's traj columns is
    fine; only COLUMNS is read).
    """

    COLUMNS = ("time", "laser_center_x", "laser_center_y", "field_center_x", "field_center_y", "field_z",
               "field_abs", "track")

    def __init__(self, params, traj):
        self.__dict__.update(params)
        if abs(self.field_uz) < 1e-9:
            raise ValueError("field_uz is 0: MarsHead reads the signed drive amplitude off the recorded field_z")
        self._n = 0
        for c in self.COLUMNS:
            if c not in traj:
                raise ValueError(f"the recorded trajectory lacks its {c} column")
            a = np.asarray(traj[c], np.float64)
            self._n = max(self._n, a.shape[0])
        self._time = np.asarray(traj["time"], np.float64)
        self._laser_x = np.asarray(traj["laser_center_x"], np.float64)
        self._laser_y = np.asarray(traj["laser_center_y"], np.float64)
        self._field_x = np.asarray(traj["field_center_x"], np.float64)
        self._field_y = np.asarray(traj["field_center_y"], np.float64)
        self._field_z = np.asarray(traj["field_z"], np.float64)
        self._field_abs = np.asarray(traj["field_abs"], np.float64)
        self._track = np.asarray(traj["track"], np.int64)
        self._dt_traj = self._time[1] - self._time[0] if len(self._time) > 1 else self.dt

    def _row(self, steps):
        """The trajectory row at the pipeline's step: the step resolves (steps x dt) to within half a row of
        the row's time, since the trajectory writes one row per output frame and the step counts output
        frames from the run start."""
        t = np.asarray(steps, np.float64) * self.dt
        return np.clip(np.rint((t - self._time[0]) / self._dt_traj).astype(np.int64), 0, self._n - 1)

    def head(self, steps):
        """Laser centre x, y (nm) and laser-on flag at the given steps: the recorded laser centre (the laser
        runs at full power across the whole sweep, approach, writing and clear-and-cool included)."""
        r = self._row(steps)
        return self._laser_x[r], self._laser_y[r], np.ones(np.shape(r), bool)

    def temperature(self, x, y, steps):
        hx, hy, on = self.head(steps)
        g = np.exp(-(x - hx) ** 2 / (2 * self.sigma_x ** 2) - (y - hy) ** 2 / (2 * self.sigma_y ** 2))
        return self.Tmin + np.where(on, (self.Tmax - self.Tmin) * g, 0.0)

    def in_field_box(self, x, y, steps):
        """Whether the recorded field reached the grain: its distance from the recorded field centre inside
        the field rectangle (the same box VAMPIRE's model builds at the head minus the NPS)."""
        r = self._row(steps)
        return (np.abs(x - self._field_x[r]) <= self.box_x / 2) & (np.abs(y - self._field_y[r]) <= self.box_y / 2)

    def field(self, steps):
        """The signed drive amplitude (T) at the given steps, as recorded: the full magnitude with the sign of
        the field's z component, so field() x field_uz is the recorded z field. Plateau Hpeak, the bit-to-bit
        sign ramps (a few rows through zero) and the approach rows' zeros come off the trajectory."""
        r = self._row(steps)
        return np.sign(self._field_z[r]) * self._field_abs[r]

    def track_of(self, y):
        return vp.Hamr.track_of(self, y)

    def track_centre(self, track):
        return vp.Hamr.track_centre(self, track)

    def freeze_lag(self, T_f):
        return vp.Hamr.freeze_lag(self, T_f)

    def laser_tracks(self, steps):
        """The track each step's laser was sweeping: the recorded track column (VAMPIRE's reconstruction
        computes it as (steps - eq - 1) // nt, see Hamr.laser_tracks)."""
        return self._track[self._row(steps)]

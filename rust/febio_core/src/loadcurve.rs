//! Load curves (ROADMAP 4.6): FEBio's point curves (FECore/PointCurve.cpp) with linear,
//! step, smooth and smooth-step interpolation and the constant, extrapolate, repeat and
//! repeat-offset extend modes, read from `<LoadData>` (2.5 `loadcurve`, 4.0
//! `load_controller type="loadcurve"`).
use crate::model::{Model, Node};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interp {
    Linear,
    Step,
    Smooth,
    SmoothStep,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extend {
    Constant,
    Extrapolate,
    Repeat,
    RepeatOffset,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LoadCurve {
    pub interp: Interp,
    pub extend: Extend,
    /// (x, y), sorted by x
    pub points: Vec<[f64; 2]>,
}

fn lerp(t: f64, t0: f64, f0: f64, t1: f64, f1: f64) -> f64 {
    f0 + (f1 - f0) * (t - t0) / (t1 - t0)
}

fn qerp(t: f64, p0: [f64; 2], p1: [f64; 2], p2: [f64; 2]) -> f64 {
    let (t0, t1, t2) = (p0[0], p1[0], p2[0]);
    let q0 = ((t2 - t) * (t1 - t)) / ((t2 - t0) * (t1 - t0));
    let q1 = ((t2 - t) * (t - t0)) / ((t2 - t1) * (t1 - t0));
    let q2 = ((t - t1) * (t - t0)) / ((t2 - t1) * (t2 - t0));
    p0[1] * q0 + p1[1] * q1 + p2[1] * q2
}

impl LoadCurve {
    pub fn new(interp: Interp, extend: Extend, points: Vec<[f64; 2]>) -> LoadCurve {
        LoadCurve {
            interp,
            extend,
            points,
        }
    }

    /// multiply all values by s (FEBio scales the points when a load curve becomes a
    /// function, e.g. `<force lc="3">0.44</force>`)
    pub fn scaled(&self, s: f64) -> LoadCurve {
        let mut c = self.clone();
        if s != 1.0 {
            for p in c.points.iter_mut() {
                p[1] *= s;
            }
        }
        c
    }

    /// index of the first point with x > t (FEBio's binarySearch)
    fn upper(&self, t: f64) -> usize {
        self.points.partition_point(|p| p[0] <= t)
    }

    /// value at t (PointCurve::value)
    pub fn value(&self, t: f64) -> f64 {
        let p = &self.points;
        let ns = p.len();
        if ns == 0 {
            return 0.0;
        }
        if ns == 1 {
            return p[0][1];
        }
        let nl = ns - 1;
        if t == p[0][0] {
            return p[0][1];
        }
        if t == p[nl][0] {
            return p[nl][1];
        }
        if t < p[0][0] || t > p[nl][0] {
            return self.extend_value(t);
        }
        match self.interp {
            Interp::Linear => {
                let n = self.upper(t);
                lerp(t, p[n - 1][0], p[n - 1][1], p[n][0], p[n][1])
            }
            Interp::Step => p[self.upper(t)][1],
            Interp::SmoothStep => {
                let n = self.upper(t);
                let (t0, t1, f0, f1) = (p[n - 1][0], p[n][0], p[n - 1][1], p[n][1]);
                let w = (t - t0) / (t1 - t0);
                let w2 = w * w;
                let w3 = w * w2;
                f0 + (f1 - f0) * w3 * (10.0 - 15.0 * w + 6.0 * w2)
            }
            Interp::Smooth => {
                if ns == 2 {
                    lerp(t, p[0][0], p[0][1], p[1][0], p[1][1])
                } else if ns == 3 {
                    qerp(t, p[0], p[1], p[2])
                } else {
                    let n = self.upper(t);
                    if n == 1 {
                        qerp(t, p[0], p[1], p[2])
                    } else if n == ns - 1 {
                        qerp(t, p[n - 2], p[n - 1], p[n])
                    } else {
                        let q1 = qerp(t, p[n - 2], p[n - 1], p[n]);
                        let q2 = qerp(t, p[n - 1], p[n], p[n + 1]);
                        lerp(t, p[n - 1][0], q1, p[n][0], q2)
                    }
                }
            }
        }
    }

    /// value outside [x_0, x_N] (PointCurve::ExtendValue)
    fn extend_value(&self, mut t: f64) -> f64 {
        let p = &self.points;
        let nl = p.len() - 1;
        let span = p[nl][0] - p[0][0];
        let dt = 0.001 * span;
        if dt == 0.0 {
            return p[0][1];
        }
        match self.extend {
            Extend::Constant => {
                if t < p[0][0] {
                    p[0][1]
                } else {
                    p[nl][1]
                }
            }
            Extend::Extrapolate => match self.interp {
                Interp::Step | Interp::SmoothStep => {
                    if t < p[0][0] {
                        p[0][1]
                    } else {
                        p[nl][1]
                    }
                }
                Interp::Linear => {
                    if t < p[0][0] {
                        lerp(t, p[0][0], p[0][1], p[1][0], p[1][1])
                    } else {
                        lerp(t, p[nl - 1][0], p[nl - 1][1], p[nl][0], p[nl][1])
                    }
                }
                Interp::Smooth => {
                    if t < p[0][0] {
                        let x = p[0][0] + dt;
                        lerp(t, p[0][0], p[0][1], x, self.value(x))
                    } else {
                        let x = p[nl][0] - dt;
                        lerp(t, x, self.value(x), p[nl][0], p[nl][1])
                    }
                }
            },
            Extend::Repeat => {
                if t < p[0][0] {
                    while t < p[0][0] {
                        t += span;
                    }
                } else {
                    while t > p[nl][0] {
                        t -= span;
                    }
                }
                self.value(t)
            }
            Extend::RepeatOffset => {
                let mut n = 0i64;
                if t < p[0][0] {
                    while t < p[0][0] {
                        t += span;
                        n -= 1;
                    }
                } else {
                    while t > p[nl][0] {
                        t -= span;
                        n += 1;
                    }
                }
                self.value(t) + n as f64 * (p[nl][1] - p[0][1])
            }
        }
    }

    /// derivative at t (PointCurve::derive: finite differences with step 1e-9 of the
    /// curve's span; one-sided outside the domain)
    pub fn derive(&self, t: f64) -> f64 {
        let p = &self.points;
        let n = p.len();
        if n <= 1 {
            return 0.0;
        }
        let (tmin, tmax) = (p[0][0], p[n - 1][0]);
        let dt = (tmax - tmin) * 1e-9;
        if t >= tmax {
            let (v2, v1, v0) = (self.value(t - 2.0 * dt), self.value(t - dt), self.value(t));
            (v2 - 4.0 * v1 + 3.0 * v0) / (2.0 * dt)
        } else if t < tmin {
            let (v0, v1, v2) = (self.value(t), self.value(t + dt), self.value(t + 2.0 * dt));
            (-v2 + 4.0 * v1 - 3.0 * v0) / (2.0 * dt)
        } else {
            (self.value(t + dt) - self.value(t - dt)) / (2.0 * dt)
        }
    }
}

fn pair(s: &str) -> Result<[f64; 2], String> {
    let v: Vec<f64> = s
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|t| !t.is_empty())
        .map(|t| {
            t.parse::<f64>()
                .map_err(|_| format!("bad load curve point '{s}'"))
        })
        .collect::<Result<_, _>>()?;
    if v.len() != 2 {
        return Err(format!("bad load curve point '{s}'"));
    }
    Ok([v[0], v[1]])
}

fn interp_of(s: &str) -> Result<Interp, String> {
    match s.trim().to_ascii_lowercase().as_str() {
        "linear" => Ok(Interp::Linear),
        "step" => Ok(Interp::Step),
        "smooth" => Ok(Interp::Smooth),
        "smooth step" | "smooth-step" | "smooth_step" => Ok(Interp::SmoothStep),
        o => Err(format!("load curve interpolation '{o}' not supported")),
    }
}

fn extend_of(s: &str) -> Result<Extend, String> {
    match s.trim().to_ascii_lowercase().as_str() {
        "constant" => Ok(Extend::Constant),
        "extrapolate" => Ok(Extend::Extrapolate),
        "repeat" => Ok(Extend::Repeat),
        "repeat offset" | "repeat_offset" => Ok(Extend::RepeatOffset),
        o => Err(format!("load curve extend mode '{o}' not supported")),
    }
}

fn from_node(n: &Node) -> Result<LoadCurve, String> {
    if n.name == "loadcurve" {
        // 2.5: <loadcurve id type extend><point>x,y</point>...
        let interp = interp_of(n.attr("type").unwrap_or("linear"))?;
        let extend = extend_of(n.attr("extend").unwrap_or("constant"))?;
        let points = n
            .children_named("point")
            .map(|p| pair(&p.text))
            .collect::<Result<_, _>>()?;
        Ok(LoadCurve::new(interp, extend, points))
    } else {
        // 4.0: <load_controller id type="loadcurve"><interpolate/><extend/><points><pt/>
        if n.attr("type") != Some("loadcurve") {
            return Err(format!(
                "load controller type '{}' not supported",
                n.attr("type").unwrap_or("")
            ));
        }
        let interp = interp_of(n.child("interpolate").map_or("linear", |c| c.text.as_str()))?;
        let extend = extend_of(n.child("extend").map_or("constant", |c| c.text.as_str()))?;
        let points = match n.child("points") {
            Some(ps) => ps
                .children
                .iter()
                .map(|p| pair(&p.text))
                .collect::<Result<_, _>>()?,
            None => Vec::new(),
        };
        Ok(LoadCurve::new(interp, extend, points))
    }
}

/// The load curves of a model, by id (`lc` attributes refer to these ids).
#[derive(Clone, Debug, Default)]
pub struct LoadCurves {
    pub curves: Vec<(i64, LoadCurve)>,
}

impl LoadCurves {
    pub fn from_model(m: &Model) -> Result<LoadCurves, String> {
        let mut curves = Vec::new();
        if let Some(sec) = m.section("LoadData") {
            for c in sec.children.iter() {
                let id: i64 = c
                    .attr("id")
                    .and_then(|s| s.trim().parse().ok())
                    .ok_or_else(|| format!("<{}> without a numeric id", c.name))?;
                curves.push((id, from_node(c)?));
            }
        }
        Ok(LoadCurves { curves })
    }

    pub fn get(&self, id: i64) -> Option<&LoadCurve> {
        self.curves.iter().find(|(i, _)| *i == id).map(|(_, c)| c)
    }

    /// value of a parameter `v` with an optional `lc` attribute at time t: v * lc(t)
    pub fn scaled_value(&self, n: &Node, t: f64) -> Result<f64, String> {
        let v = n
            .value()
            .ok_or_else(|| format!("<{}>: not a number", n.name))?;
        match n.attr("lc") {
            None => Ok(v),
            Some(lc) => {
                let id: i64 = lc.trim().parse().map_err(|_| format!("bad lc '{lc}'"))?;
                let c = self
                    .get(id)
                    .ok_or_else(|| format!("unknown load curve {id}"))?;
                Ok(v * c.value(t))
            }
        }
    }
}

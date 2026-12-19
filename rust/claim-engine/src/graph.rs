//! Topologically ordered four-state graph. Indices are local to one thread or WASM instance.
use crate::bm_belnap;
use std::cell::RefCell;
use std::collections::BTreeSet;

const BAD: u32 = 255;

struct Node {
    op: u32,
    state: u32,
    inputs: Vec<usize>,
    users: Vec<usize>,
}

#[derive(Default)]
pub struct Graph {
    nodes: Vec<Node>,
    edges: usize,
    pending: Vec<usize>,
    visited: usize,
    pub(crate) changed: Vec<usize>,
}

impl Graph {
    fn eval(&self, op: u32, inputs: &[usize]) -> u32 {
        let mut states = inputs.iter().map(|i| self.nodes[*i].state);
        if op == 2 {
            bm_belnap(2, states.next().unwrap(), 0)
        } else {
            states.reduce(|x, y| bm_belnap(op, x, y)).unwrap()
        }
    }

    /// Op 4 adds an observed leaf. 0..3 match bm_belnap.
    pub fn add(&mut self, op: u32, value: u32, inputs: Vec<usize>) -> u32 {
        self.insert(op, value, inputs, false)
    }

    pub(crate) fn insert(&mut self, op: u32, value: u32, inputs: Vec<usize>, restore: bool) -> u32 {
        let index = self.nodes.len();
        if op > 4
            || value > 3
            || index >= 2_100_000
            || self.edges + inputs.len() > 8_000_000
            || (op == 4) != inputs.is_empty()
            || op == 2 && inputs.len() != 1
            || inputs.iter().any(|&i| i >= index)
        {
            return BAD;
        }
        let state = if op == 4 || restore {
            value
        } else {
            self.eval(op, &inputs)
        };
        self.edges += inputs.len();
        for i in &inputs {
            self.nodes[*i].users.push(index);
        }
        self.nodes.push(Node {
            op,
            state,
            inputs,
            users: vec![],
        });
        state
    }

    fn propagate(&mut self, changes: &[(usize, u32)]) {
        let mut dirty = BTreeSet::new();
        self.changed.clear();
        self.visited = changes.len();
        for &(i, value) in changes {
            if value != self.nodes[i].state {
                self.changed.push(i);
                self.nodes[i].state = value;
                dirty.extend(self.nodes[i].users.iter().copied());
            }
        }
        while let Some(i) = dirty.pop_first() {
            self.visited += 1;
            let node = &self.nodes[i];
            let new = self.eval(node.op, &node.inputs);
            if new != node.state {
                dirty.extend(node.users.iter().copied());
                self.changed.push(i);
                self.nodes[i].state = new;
            }
        }
    }

    pub fn update(&mut self, changes: &[(usize, u32)]) -> Option<usize> {
        self.changed.clear();
        let mut ids = BTreeSet::new();
        if changes
            .iter()
            .any(|&(i, v)| v > 3 || !ids.insert(i) || self.nodes.get(i).map(|n| n.op) != Some(4))
        {
            return None;
        }
        self.propagate(changes);
        Some(self.visited)
    }

    pub fn state(&self, id: usize) -> u32 {
        self.nodes.get(id).map_or(BAD, |node| node.state)
    }

    pub fn probe(&mut self, index: usize, new: u32, root: usize) -> u32 {
        let old = self.state(index);
        if old > 3 || new > 3 || root >= self.nodes.len() {
            return BAD;
        }
        self.propagate(&[(index, new)]);
        let answer = self.state(root);
        self.propagate(&[(index, old)]);
        answer
    }
}

thread_local! {
    static GRAPH: RefCell<Graph> = RefCell::new(Graph::default());
    static PATCH: RefCell<Vec<(usize,u32)>> = const {RefCell::new(Vec::new())};
    static DATA: RefCell<Vec<(f64,f64)>> = const {RefCell::new(Vec::new())};
}

#[no_mangle]
pub extern "C" fn bm_graph_reset() {
    PATCH.with(|p| p.borrow_mut().clear());
    GRAPH.with(|g| *g.borrow_mut() = Graph::default());
}

/// Buffer a batch until bm_apply. A malformed batch cannot commit any changes.
#[no_mangle]
pub extern "C" fn bm_stage(index: u32, value: u32) -> u32 {
    PATCH.with(|p| {
        let mut patch = p.borrow_mut();
        if patch.len() >= 2_100_000 {
            patch[0].1 = BAD;
            return BAD;
        }
        patch.push((index as usize, value));
        0
    })
}

/// Return the number of nodes revisited, or UINT32_MAX on atomic rejection.
/// A valid update can visit exactly 255 nodes, so BAD is ambiguous here.
#[no_mangle]
pub extern "C" fn bm_apply() -> u32 {
    PATCH.with(|p| {
        let mut patch = p.borrow_mut();
        let count = GRAPH.with(|g| g.borrow_mut().update(&patch));
        patch.clear();
        count.map_or(u32::MAX, |n| n as u32)
    })
}

#[no_mangle]
pub extern "C" fn bm_edge(index: u32) -> u32 {
    GRAPH.with(|g| {
        let mut x = g.borrow_mut();
        if x.pending.len() >= 16384 || index as usize >= x.nodes.len() {
            return BAD;
        }
        x.pending.push(index as usize);
        0
    })
}

#[no_mangle]
pub extern "C" fn bm_node(op: u32, value: u32) -> u32 {
    GRAPH.with(|g| {
        let mut x = g.borrow_mut();
        let inputs = std::mem::take(&mut x.pending);
        x.add(op, value, inputs)
    })
}

#[no_mangle]
pub extern "C" fn bm_probe(index: u32, value: u32, root: u32) -> u32 {
    GRAPH.with(|g| g.borrow_mut().probe(index as usize, value, root as usize))
}

#[no_mangle]
pub extern "C" fn bm_state(index: u32) -> u32 {
    GRAPH.with(|g| g.borrow().state(index as usize))
}

#[no_mangle]
pub extern "C" fn bm_interval(x: f64, lo: f64, hi: f64) -> u32 {
    if !(x.is_finite() && lo.is_finite() && hi.is_finite() && lo <= hi) {
        return BAD;
    }
    (lo..=hi).contains(&x).into()
}

#[no_mangle]
pub extern "C" fn bm_data_reset() {
    DATA.with(|d| d.borrow_mut().clear());
}

#[no_mangle]
pub extern "C" fn bm_push(x: f64, y: f64) -> u32 {
    DATA.with(|d| {
        let mut data = d.borrow_mut();
        if !x.is_finite() || !y.is_finite() || data.len() >= 1_000_000 {
            return BAD;
        }
        data.push((x, y));
        0
    })
}

// Neumaier compensation for cancellation when pooling signed estimates.
fn sum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut correction) = (0.0f64, 0.0);
    for v in values {
        let t = s + v;
        correction += if s.abs() >= v.abs() {
            (s - t) + v
        } else {
            (v - t) + s
        };
        s = t;
    }
    s + correction
}

/// Return a quantitative intermediate or NaN for invalid data. BH takes the
/// complete family. Other operations take (effect,SE) pairs or (BF,0).
#[no_mangle]
pub extern "C" fn bm_stat(op: u32, parameter: f64) -> f64 {
    DATA.with(|d| {
        let data = d.borrow();
        if data.is_empty() || !parameter.is_finite() {
            return f64::NAN;
        }
        match op {
            0..=2 if data.len() >= 2 && data.iter().all(|&(_, se)| se > 0.) => {
                let w = |se: f64| 1. / (se * se);
                let mean =
                    sum(data.iter().map(|&(x, s)| x * w(s))) / sum(data.iter().map(|&(_, s)| w(s)));
                let q = sum(data.iter().map(|&(x, s)| w(s) * (x - mean).powi(2)));
                if !mean.is_finite() || !q.is_finite() {
                    return f64::NAN;
                }
                match op {
                    0 => mean,
                    1 => q,
                    _ if q > 0. => (100. * (q - data.len() as f64 + 1.) / q).max(0.),
                    _ => 0.,
                }
            }
            3 if parameter > 0. && parameter < 1. && data.iter().all(|&(x, _)| x > 0.) => {
                let odds = sum([parameter.ln(), -(-parameter).ln_1p()]
                    .into_iter()
                    .chain(data.iter().map(|&(x, _)| x.ln())));
                let z = (-odds.abs()).exp();
                if odds >= 0. {
                    1. / (1. + z)
                } else {
                    z / (1. + z)
                }
            }
            4 | 5 => {
                // Operation 4 preserves exact historical BH checks. Operation 5
                // carries the visible significant digits of the two columns.
                let digits = if op == 5 { parameter as u32 } else { 0 };
                let (dp, dq) = (digits / 100, digits % 100);
                if op == 5
                    && (digits as f64 != parameter
                        || [dp, dq].iter().any(|n| *n != 0 && !(6..=15).contains(n)))
                {
                    return f64::NAN;
                }
                let radius = |v: f64, d: u32| {
                    if v <= 0. || d == 0 {
                        0.
                    } else {
                        0.5 * 10f64.powi(v.log10().floor() as i32 - d as i32 + 1)
                    }
                };
                let mut family = data.clone();
                family.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(b.1.total_cmp(&a.1)));
                let (mut low, mut high) = (1.0f64, 1.0f64);
                for (i, &(p, measured)) in family.iter().enumerate() {
                    if !(0.0..=1.0).contains(&p) || !(p..=1.0).contains(&measured) {
                        return f64::NAN;
                    }
                    let scale = |v: f64| v * family.len() as f64 / (family.len() - i) as f64;
                    low = low.min(scale(p - radius(p, dp)));
                    high = high.min(scale(p + radius(p, dp)));
                    let slack = 1e-12 * high.max(measured) + radius(measured, dq);
                    let mismatch = if op == 4 {
                        (high - measured).abs() > slack
                    } else {
                        measured < low - slack || measured > high + slack
                    };
                    if mismatch {
                        return 0.;
                    }
                }
                1.
            }
            6 if data.iter().all(|&(v, _)| v > 0.) => {
                if data.iter().any(|&(v, _)| v >= 10.) && data.iter().any(|&(v, _)| v <= 0.1) {
                    1.
                } else {
                    0.
                }
            }
            _ => f64::NAN,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn quantitative_rounding_and_conflicts() {
        bm_data_reset();
        bm_push(0.01234567, 0.02469135);
        bm_push(0.1234567, 0.1234567);
        assert_eq!(bm_stat(4, 0.), 0.);
        assert_eq!(bm_stat(5, 707.), 1.);
        assert!(bm_stat(5, 207.).is_nan());
        bm_data_reset();
        bm_push(10., 0.);
        assert_eq!(bm_stat(6, 0.), 0.);
        bm_push(0.1, 0.);
        assert_eq!(bm_stat(6, 0.), 1.);
    }
    #[test]
    fn shared_proof_and_atomic_patch() {
        let mut g = Graph::default();
        assert_eq!(g.add(0, 0, vec![0]), BAD);
        g.add(4, 0, vec![]);
        g.add(4, 2, vec![]);
        g.add(3, 0, vec![0, 1]);
        g.add(2, 0, vec![2]);
        g.add(1, 0, vec![0, 3]);
        assert_eq!(g.probe(0, 1, 2), 3);
        assert_eq!(g.state(2), 2);
        assert_eq!(g.update(&[(0, 1), (2, 1)]), None);
        assert_eq!(g.state(0), 0);
        assert_eq!(g.update(&[(0, 1), (1, 1)]), Some(5));
        assert_eq!(g.state(4), 1);
    }
    #[test]
    fn batch_abi_rejects_duplicates_and_restores_after_probe() {
        bm_graph_reset();
        assert_eq!(bm_node(4, 0), 0);
        assert_eq!(bm_node(4, 1), 1);
        for i in 0..2 {
            assert_eq!(bm_edge(i), 0);
        }
        assert_eq!(bm_node(0, 0), 0);
        for changes in [
            [(0, 1), (0, 2)],
            [(0, 1), (1, 4)],
            [(0, 1), (2, 0)],
            [(0, 1), (99, 2)],
        ] {
            for (i, v) in changes {
                assert_eq!(bm_stage(i, v), 0);
            }
            assert_eq!(bm_apply(), u32::MAX);
            assert_eq!((bm_state(0), bm_state(1), bm_state(2)), (0, 1, 0));
        }
        assert_eq!(bm_stage(0, 1), 0);
        assert_eq!(bm_stage(1, 2), 0);
        assert_eq!(bm_apply(), 3);
        assert_eq!(bm_probe(1, 1, 2), 1);
        assert_eq!(bm_state(2), 2);
        assert_eq!(bm_apply(), 0);
        bm_stage(0, 1);
        bm_graph_reset();
        assert_eq!(bm_apply(), 0);
    }

    #[test]
    fn quantitative_contract() {
        bm_data_reset();
        bm_push(1., 1.);
        bm_push(3., 1.);
        assert_eq!(bm_stat(0, 0.), 2.);
        assert_eq!(bm_stat(2, 0.), 50.);
        assert!((bm_stat(3, 0.5) - 0.75).abs() < 1e-12);
        bm_data_reset();
        bm_push(0.01, 0.02);
        bm_push(0.4, 0.4);
        assert_eq!(bm_stat(4, 0.), 1.);
        bm_push(0.03, 0.03);
        assert_eq!(bm_stat(4, 0.), 0.);
        assert_eq!(bm_interval(1., 1., 2.), 1);
        assert_eq!(bm_interval(1., 2., 1.), BAD);
    }
}

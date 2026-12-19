//! Isolated resident graphs for the native and WebAssembly ABI. No raw pointers.
//! A handle is local to the creating thread or WASM instance and is never reused.
use crate::graph::Graph;
use std::cell::RefCell;
use std::collections::BTreeMap;

const ERROR: u32 = u32::MAX;
type Dist = [f64; 4];

struct Factor {
    variable: u32,
    next: Vec<usize>,
    marginal: Dist,
}

#[derive(Default)]
struct Distribution {
    probabilities: Vec<f64>,
    conditional: Vec<Dist>,
    bits: f64,
}

#[derive(Default)]
struct Engine {
    graph: Graph,
    bounds: BTreeMap<u32, Interval>,
    inputs: Vec<usize>,
    delta: Vec<(usize, u32)>,
    factors: Vec<Factor>,
    variables: BTreeMap<u32, Distribution>,
    arms: Vec<(usize, f64)>,
    edges: usize,
    solved: bool,
}

thread_local! {
    static INSTANCES: RefCell<(u32, BTreeMap<u32, Engine>)> = const {
        RefCell::new((0, BTreeMap::new()))
    };
}

fn with(id: u32, f: impl FnOnce(&mut Engine) -> u32) -> u32 {
    INSTANCES.with(|slot| slot.borrow_mut().1.get_mut(&id).map_or(ERROR, f))
}

#[no_mangle]
pub extern "C" fn bm_new() -> u32 {
    INSTANCES.with(|slot| {
        let mut all = slot.borrow_mut();
        if all.0 >= ERROR - 1 || all.1.len() >= 128 {
            return ERROR;
        }
        all.0 += 1;
        let id = all.0;
        all.1.insert(id, Engine::default());
        id
    })
}

#[no_mangle]
pub extern "C" fn bm_drop(id: u32) -> u32 {
    INSTANCES.with(|slot| slot.borrow_mut().1.remove(&id).is_none() as u32)
}

#[no_mangle]
pub extern "C" fn bm_link(id: u32, index: u32) -> u32 {
    with(id, |e| {
        if e.inputs.len() >= 2_100_000 || e.graph.state(index as usize) > 3 {
            e.inputs.clear();
            return ERROR;
        }
        e.inputs.push(index as usize);
        0
    })
}

#[no_mangle]
pub extern "C" fn bm_append(id: u32, op: u32, value: u32) -> u32 {
    with(id, |e| {
        e.graph.add(op, value, std::mem::take(&mut e.inputs))
    })
}

/// Restore a previously authenticated snapshot. Never used for receipt verification.
#[no_mangle]
pub extern "C" fn bm_restore(id: u32, op: u32, value: u32) -> u32 {
    with(id, |e| {
        e.graph
            .insert(op, value, std::mem::take(&mut e.inputs), true)
    })
}

#[no_mangle]
pub extern "C" fn bm_read(id: u32, index: u32) -> u32 {
    with(id, |e| e.graph.state(index as usize))
}

#[no_mangle]
pub extern "C" fn bm_change(id: u32, index: u32, value: u32) -> u32 {
    with(id, |e| {
        if e.delta.len() >= 2_100_000 {
            e.delta[0].1 = ERROR;
            return ERROR;
        }
        e.delta.push((index as usize, value));
        0
    })
}

#[no_mangle]
pub extern "C" fn bm_commit(id: u32) -> u32 {
    with(id, |e| {
        let delta = std::mem::take(&mut e.delta);
        e.graph.update(&delta).map_or(ERROR, |n| n as u32)
    })
}

#[no_mangle]
pub extern "C" fn bm_changed(id: u32, offset: u32) -> u32 {
    with(id, |e| {
        e.graph
            .changed
            .get(offset as usize)
            .map_or(ERROR, |&v| v as u32)
    })
}

/// 0 is a miss, 1 and 2 are entailed answers. Use the same op codes as bm_compare.
#[no_mangle]
pub extern "C" fn bm_subsume(op: u32, x: f64, state: u32, query: u32, y: f64) -> u32 {
    if !(2..=5).contains(&op)
        || !(2..=5).contains(&query)
        || !x.is_finite()
        || !y.is_finite()
        || !matches!(state, 1 | 2)
    {
        return 0;
    }
    let upper = (op < 4) == (state == 1);
    let strict = (op % 2 == 0) == (state == 1);
    let supports = (query < 4) == upper;
    let target_strict = (query % 2 == 0) == supports;
    if (if upper { x < y } else { x > y }) || (x == y && (strict || !target_strict)) {
        if supports {
            1
        } else {
            2
        }
    } else {
        0
    }
}

#[derive(Clone, Copy)]
struct Endpoint {
    op: u32,
    value: f64,
    state: u32,
    proof: u32,
}

impl Endpoint {
    fn strict(self) -> bool {
        (self.op % 2 == 0) == (self.state == 1)
    }

    fn stronger(self, old: Self, upper: bool) -> bool {
        if self.value != old.value {
            (self.value < old.value) == upper
        } else if self.strict() != old.strict() {
            self.strict()
        } else {
            self.proof < old.proof
        }
    }
}

#[derive(Default)]
struct Interval {
    lower: Option<Endpoint>,
    upper: Option<Endpoint>,
}

impl Interval {
    fn add(&mut self, v: Endpoint) {
        let upper = (v.op < 4) == (v.state == 1);
        let slot = if upper {
            &mut self.upper
        } else {
            &mut self.lower
        };
        if slot.map_or(true, |old| v.stronger(old, upper)) {
            *slot = Some(v);
        }
    }

    fn find(&self, op: u32, value: f64) -> u32 {
        if let (Some(a), Some(b)) = (self.lower, self.upper) {
            if a.value > b.value || a.value == b.value && (a.strict() || b.strict()) {
                return 0;
            }
        }
        for end in [self.lower, self.upper].into_iter().flatten() {
            let state = bm_subsume(end.op, end.value, end.state, op, value);
            if state != 0 {
                return (end.proof << 2) | state;
            }
        }
        0
    }
}

/// Each slot belongs to one authenticated field in one frozen edition.
#[no_mangle]
pub extern "C" fn bm_bound(id: u32, slot: u32, op: u32, x: f64, state: u32, proof: u32) -> u32 {
    if slot >= 65536 || !(2..=5).contains(&op) || !x.is_finite() || proof >= 65536 || state > 3 {
        return ERROR;
    }
    with(id, |e| {
        if state == 1 || state == 2 {
            e.bounds.entry(slot).or_default().add(Endpoint {
                op,
                value: x,
                state,
                proof,
            });
        }
        0
    })
}

/// Zero means no proof. Otherwise the high bits identify the original
/// premise and the low two bits give the inferred truth state.
#[no_mangle]
pub extern "C" fn bm_find(id: u32, slot: u32, op: u32, y: f64) -> u32 {
    if slot >= 65536 || !(2..=5).contains(&op) || !y.is_finite() {
        return ERROR;
    }
    with(id, |e| {
        e.bounds.get(&slot).map_or(0, |bounds| bounds.find(op, y))
    })
}

fn entropy(p: &Dist) -> f64 {
    -p.iter()
        .filter(|&&v| v > 0.)
        .map(|v| v * v.log2())
        .sum::<f64>()
}

impl Engine {
    fn dist(&self, index: usize) -> Dist {
        if index < 4 {
            let mut out = [0.; 4];
            out[index] = 1.;
            out
        } else {
            self.factors[index - 4].marginal
        }
    }
    fn factor(&mut self, variable: u32) -> u32 {
        let arms = std::mem::take(&mut self.arms);
        let weights: Vec<f64> = arms.iter().map(|&(_, p)| p).collect();
        if variable >= 2_100_000
            || arms.is_empty()
            || self.edges + arms.len() > 1_000_000
            || (weights.iter().sum::<f64>() - 1.).abs() > 1e-10
            || arms
                .iter()
                .any(|&(i, _)| i >= 4 && self.factors[i - 4].variable <= variable)
        {
            return ERROR;
        }
        let mut marginal = [0.; 4];
        for &(i, p) in &arms {
            let child = self.dist(i);
            for t in 0..4 {
                marginal[t] += p * child[t];
            }
        }
        let dist = self.variables.entry(variable).or_default();
        if !dist.probabilities.is_empty() && dist.probabilities != weights {
            return ERROR;
        }
        dist.probabilities = weights;
        self.edges += arms.len();
        self.factors.push(Factor {
            variable,
            next: arms.into_iter().map(|(i, _)| i).collect(),
            marginal,
        });
        self.solved = false;
        (self.factors.len() + 3) as u32
    }

    // Sum-product and reverse prefix masses give every I(action; decision)
    // without one full graph replay per outcome. Skipped variables retain
    // the marginal distribution on paths where they have no effect.
    fn solve(&mut self, root: usize) -> u32 {
        if root >= self.factors.len() + 4 || !self.arms.is_empty() {
            return ERROR;
        }
        let base = self.dist(root);
        for dist in self.variables.values_mut() {
            dist.conditional = vec![base; dist.probabilities.len()];
        }
        let mut mass = vec![0.; self.factors.len() + 4];
        mass[root] = 1.;
        for (idx, node) in self.factors.iter().enumerate().rev() {
            let visit = mass[idx + 4];
            if visit == 0. {
                continue;
            }
            for (k, &j) in node.next.iter().enumerate() {
                let child = self.dist(j);
                let dist = self.variables.get_mut(&node.variable).unwrap();
                mass[j] += visit * dist.probabilities[k];
                for t in 0..4 {
                    dist.conditional[k][t] += visit * (child[t] - node.marginal[t]);
                }
            }
        }
        let h = entropy(&base);
        for dist in self.variables.values_mut() {
            let conditional = dist
                .probabilities
                .iter()
                .zip(&dist.conditional)
                .map(|(p, row)| p * entropy(row))
                .sum::<f64>();
            let gain = h - conditional;
            dist.bits = if gain > h * 1e-13 { gain } else { 0. };
        }
        self.solved = true;
        0
    }
}

#[no_mangle]
pub extern "C" fn bm_arm(id: u32, child: u32, probability: f64) -> u32 {
    with(id, |e| {
        if child as usize >= 4 + e.factors.len()
            || !(0. ..=1.).contains(&probability)
            || e.arms.len() >= 256
        {
            e.arms.clear();
            return ERROR;
        }
        e.arms.push((child as usize, probability));
        0
    })
}

#[no_mangle]
pub extern "C" fn bm_factor(id: u32, variable: u32) -> u32 {
    with(id, |e| e.factor(variable))
}

#[no_mangle]
pub extern "C" fn bm_solve(id: u32, root: u32) -> u32 {
    with(id, |e| e.solve(root as usize))
}

#[no_mangle]
pub extern "C" fn bm_bits(id: u32, variable: u32) -> f64 {
    INSTANCES.with(|slot| {
        slot.borrow()
            .1
            .get(&id)
            .filter(|e| e.solved)
            .map(|e| e.variables.get(&variable).map_or(0., |d| d.bits))
            .unwrap_or(f64::NAN)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn independent_handles_and_rejected_updates() {
        let a = bm_new();
        let b = bm_new();
        assert_eq!(bm_append(a, 4, 0), 0);
        assert_eq!(bm_append(b, 4, 2), 2);
        assert_eq!(bm_link(a, 0), 0);
        assert_eq!(bm_append(a, 2, 0), 0);
        bm_change(a, 0, 1);
        bm_change(a, 1, 3);
        assert_eq!(bm_commit(a), ERROR);
        assert_eq!(bm_read(a, 0), 0);
        bm_change(a, 0, 1);
        assert_eq!(bm_commit(a), 2);
        assert_eq!(bm_read(a, 1), 2);
        assert_eq!(bm_changed(a, 1), 1);
        assert_eq!(bm_read(b, 0), 2);
        assert_eq!(bm_drop(a), 0);
        assert_eq!(bm_read(a, 0), ERROR);
        assert_eq!(bm_drop(a), 1);
        bm_drop(b);
    }

    #[test]
    fn and_factors_propagate_bypassed_paths() {
        let id = bm_new();
        assert_eq!(bm_arm(id, 1, f64::NAN), ERROR);
        bm_arm(id, 1, 0.5);
        bm_arm(id, 2, 0.5);
        assert_eq!(bm_factor(id, 1), 4);
        bm_arm(id, 4, 0.5);
        bm_arm(id, 2, 0.5);
        assert_eq!(bm_factor(id, 0), 5);
        assert_eq!(bm_solve(id, 5), 0);
        for i in 0..2 {
            assert!((bm_bits(id, i) - 0.31127812445913283).abs() < 1e-12);
        }
        assert_eq!(bm_solve(id, 4), 0);
        assert_eq!(bm_bits(id, 0), 0.);
        assert_eq!(bm_bits(id, 1), 1.);
        bm_drop(id);
    }

    #[test]
    fn indexed_bounds_keep_strictest_proof_and_isolate_fields() {
        let id = bm_new();
        assert_eq!(bm_bound(id, 0, 2, 0.05, 1, 0), 0);
        assert_eq!(bm_bound(id, 0, 3, 0.001, 1, 1), 0);
        assert_eq!(bm_find(id, 0, 2, 0.001), 0);
        assert_eq!(bm_bound(id, 0, 2, 0.001, 1, 2), 0);
        assert_eq!(bm_find(id, 0, 2, 0.01), 9);
        assert_eq!(bm_find(id, 0, 5, 0.001), 10);
        assert_eq!(bm_bound(id, 1, 2, 0.05, 2, 3), 0);
        assert_eq!(bm_find(id, 1, 2, 0.001), 14);
        assert_eq!(bm_find(id, 0, 2, 0.01), 9);
        assert_eq!(bm_bound(id, 0, 5, 0.001, 1, 4), 0);
        assert_eq!(bm_find(id, 0, 2, 0.1), 0); // contradictory endpoints
        assert_eq!(bm_bound(id, 2, 4, 0.1, 3, 5), 0);
        assert_eq!(bm_find(id, 2, 4, 0.01), 0);
        assert_eq!(bm_bound(id, 2, 4, f64::NAN, 1, 2), ERROR);
        assert_eq!(bm_drop(id), 0);
        assert_eq!(bm_find(id, 1, 2, 0.001), ERROR);
    }

    #[test]
    fn strict_implication_does_not_reverse() {
        assert_eq!(bm_subsume(2, 0.001, 1, 2, 0.05), 1);
        assert_eq!(bm_subsume(2, 0.05, 2, 2, 0.001), 2);
        assert_eq!(bm_subsume(3, 1., 1, 2, 1.), 0);
        assert_eq!(bm_subsume(2, 1., 1, 5, 1.), 2);
        for v in [0, 3] {
            assert_eq!(bm_subsume(2, 1., v, 2, 2.), 0);
        }
    }
}

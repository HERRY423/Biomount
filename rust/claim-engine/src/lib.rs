//! Stateful conjunctions over prevalidated scalar observations, with sparse invalidation.
pub mod graph;
pub mod resident;
#[cfg(not(target_arch = "wasm32"))]
mod radar;

use std::mem::discriminant;

#[derive(Clone, Copy, PartialEq, PartialOrd, Debug)]
pub enum Value {
    Int(u64),
    Frequency(f64),
    Real(f64),
    Missing,
}

impl Value {
    pub fn parse(token: &str) -> Result<Self, &'static str> {
        if token == "?" {
            return Ok(Self::Missing);
        }
        if let Some(text) = token.strip_prefix('i') {
            return text.parse().map(Self::Int).map_err(|_| "invalid integer");
        }
        if let Some(text) = token.strip_prefix('f') {
            if let Ok(x) = text.parse::<f64>() {
                if (0.0..=1.0).contains(&x) {
                    return Ok(Self::Frequency(x));
                }
            }
        }
        if let Some(text) = token.strip_prefix('r') {
            if let Ok(x) = text.parse::<f64>() {
                if x.is_finite() {
                    return Ok(Self::Real(x));
                }
            }
        }
        Err("invalid scalar")
    }
}

#[derive(Clone, Debug)]
pub enum Test {
    Equal(Value),
    NotEqual(Value),
    Less(Value),
    AtMost(Value),
    Greater(Value),
    AtLeast(Value),
    In(Vec<Value>),
}

impl Test {
    pub fn parse(op: &str, token: &str) -> Result<Self, &'static str> {
        let v = || Value::parse(token);
        Ok(match op {
            "==" => Self::Equal(v()?),
            "!=" => Self::NotEqual(v()?),
            "<" => Self::Less(v()?),
            "<=" => Self::AtMost(v()?),
            ">" => Self::Greater(v()?),
            ">=" => Self::AtLeast(v()?),
            "in" => Self::In(
                token
                    .split(',')
                    .map(Value::parse)
                    .collect::<Result<_, _>>()?,
            ),
            _ => return Err("invalid predicate"),
        })
    }

    fn targets(&self) -> &[Value] {
        match self {
            Self::In(xs) => xs,
            Self::Equal(t)
            | Self::NotEqual(t)
            | Self::Less(t)
            | Self::AtMost(t)
            | Self::Greater(t)
            | Self::AtLeast(t) => std::slice::from_ref(t),
        }
    }

    fn matches(&self, actual: Value) -> bool {
        match self {
            Self::Equal(t) => actual == *t,
            Self::NotEqual(t) => actual != *t,
            Self::Less(t) => actual < *t,
            Self::AtMost(t) => actual <= *t,
            Self::Greater(t) => actual > *t,
            Self::AtLeast(t) => actual >= *t,
            Self::In(xs) => xs.contains(&actual),
        }
    }
}

pub type Rule = Vec<(usize, Test)>;

#[derive(Default)]
pub struct Engine {
    values: Vec<Value>,
    users: Vec<Vec<usize>>,
    rules: Vec<Rule>,
    states: Vec<u8>,
}

impl Engine {
    pub fn new(values: Vec<Value>) -> Self {
        Self {
            users: vec![Vec::new(); values.len()],
            values,
            ..Self::default()
        }
    }

    pub fn states(&self) -> &[u8] {
        &self.states
    }

    pub fn register(&mut self, rule: Rule) -> Result<(), &'static str> {
        if rule.is_empty() {
            return Err("empty conjunction");
        }
        for (i, test) in &rule {
            let current = self.values.get(*i).ok_or("unknown observation")?;
            let targets = test.targets();
            if targets.is_empty()
                || targets.iter().any(|v| {
                    *v == Value::Missing
                        || discriminant(v) != discriminant(&targets[0])
                        || (*current != Value::Missing && discriminant(v) != discriminant(current))
                })
            {
                return Err("invalid comparison type");
            }
        }
        let index = self.rules.len();
        for (i, _) in &rule {
            if self.users[*i].last() != Some(&index) {
                self.users[*i].push(index);
            }
        }
        self.states.push(self.evaluate(&rule));
        self.rules.push(rule);
        Ok(())
    }

    fn evaluate(&self, rule: &Rule) -> u8 {
        let mut result = b'1';
        for (i, test) in rule {
            let actual = self.values[*i];
            // A false premise never masks an incomplete or incompatible observation.
            if actual == Value::Missing || discriminant(&actual) != discriminant(&test.targets()[0])
            {
                return b'?';
            }
            if !test.matches(actual) {
                result = b'0';
            }
        }
        result
    }

    pub fn update(&mut self, patch: &[(usize, Value)]) -> Result<Vec<usize>, &'static str> {
        if patch.windows(2).any(|w| w[0].0 >= w[1].0)
            || patch.last().is_some_and(|(i, _)| *i >= self.values.len())
        {
            return Err("expected ascending distinct observation IDs");
        }
        let mut affected = Vec::new();
        for &(i, value) in patch {
            if self.values[i] != value {
                self.values[i] = value;
                affected.extend_from_slice(&self.users[i]);
            }
        }
        affected.sort_unstable();
        affected.dedup();
        for &index in &affected {
            self.states[index] = self.evaluate(&self.rules[index]);
        }
        Ok(affected)
    }

    pub fn agrees_with_full_scan(&self) -> bool {
        self.rules
            .iter()
            .zip(&self.states)
            .all(|(rule, &old)| self.evaluate(rule) == old)
    }
}

#[cfg(test)]
mod tests {
    use super::{Engine, Test::*, Value::*};

    #[test]
    fn signed_effects_and_finite_values() {
        let mut engine = Engine::new(vec![Real(-1.5)]);
        engine.register(vec![(0, Less(Real(-0.5)))]).unwrap();
        assert_eq!(engine.states, b"1");
        engine.update(&[(0, Real(0.1))]).unwrap();
        assert_eq!(engine.states, b"0");
        assert!(super::Value::parse("rNaN").is_err());
        assert!(super::Value::parse("f-0.1").is_err());
    }

    #[test]
    fn only_revisit_distinct_dependents_and_recover_after_gaps() {
        let mut engine = Engine::new(vec![Int(1), Int(3), Frequency(0.01)]);
        engine
            .register(vec![
                (0, AtLeast(Int(2))),
                (1, In(vec![Int(1), Int(3)])),
                (0, AtMost(Int(4))),
            ])
            .unwrap();
        engine.register(vec![(1, NotEqual(Int(3)))]).unwrap();
        engine.register(vec![(2, Less(Frequency(0.02)))]).unwrap();
        assert_eq!(engine.states, b"001");
        assert_eq!(engine.update(&[(1, Missing)]).unwrap(), [0, 1]);
        assert_eq!(engine.states, b"??1");
        assert!(engine
            .update(&[(1, Missing), (2, Frequency(0.01))])
            .unwrap()
            .is_empty());
        assert_eq!(engine.update(&[(0, Int(2)), (1, Int(1))]).unwrap(), [0, 1]);
        assert_eq!(engine.states, b"111");
        assert!(engine.agrees_with_full_scan());
    }

    #[test]
    fn reject_bad_rules_and_non_atomic_patches() {
        let mut e = Engine::new(vec![Int(7)]);
        assert!(e.register(vec![]).is_err());
        assert!(e.register(vec![(0, Equal(Frequency(0.1)))]).is_err());
        assert!(e.register(vec![(1, Equal(Int(0)))]).is_err());
        e.register(vec![(0, Greater(Int(1)))]).unwrap();
        assert!(e.update(&[(0, Int(0)), (1, Int(0))]).is_err());
        assert!(e.update(&[(0, Int(0)), (0, Int(1))]).is_err());
        assert!(e.agrees_with_full_scan());
    }
}

/// Evidence bits are 1 for support and 2 for refutation, independently.
/// Keep this ABI separate from the three-valued BCR v1 decisions.
#[no_mangle]
pub extern "C" fn bm_belnap(op: u32, a: u32, b: u32) -> u32 {
    if a > 3 || b > 3 {
        return 255;
    }
    match op {
        0 => (a & b & 1) | ((a | b) & 2), // truth conjunction
        1 => ((a | b) & 1) | (a & b & 2), // truth disjunction
        2 => ((a & 1) << 1) | (a >> 1),   // negation
        3 => a | b,                       // information join
        4 if a == b => 0,                 // unchanged
        4 if b == 1 => 1,                 // now_supported
        4 if b == 3 => 2,                 // conflicted
        4 if b == 0 => 5,                 // lost_evidence
        4 if a == 1 => 3,                 // now_false
        4 => 4,                           // now_falsified
        _ => 255,
    }
}

#[test]
fn contradiction_and_uncertainty() {
    assert_eq!(bm_belnap(0, 1, 2), 2);
    assert_eq!(bm_belnap(3, 1, 2), 3);
    assert_eq!(bm_belnap(3, 0, 0), 0);
    assert_eq!(bm_belnap(2, 3, 0), 3);
    assert_eq!(bm_belnap(4, 0, 1), 1);
    assert_eq!(bm_belnap(4, 1, 2), 3);
    assert_eq!(bm_belnap(4, 2, 4), 255);
}

/// Scalar kernel for the browser profile. No allocations or host callbacks.
/// Operations 0..5 compare review stars. 6..8 use 0=false, 1=true, 2=unknown.
/// Status 9 maps a pair to false/holds/undetermined/baseline_false.
/// Unknown or invalid inputs never count as a passing comparison.
#[no_mangle]
pub extern "C" fn bm_decide(op: u32, a: u32, b: u32) -> u32 {
    match op {
        0..=5 if a <= 4 && b <= 4 => {
            let value = Value::Int(b.into());
            let test = match op {
                0 => Test::Equal(value),
                1 => Test::NotEqual(value),
                2 => Test::Less(value),
                3 => Test::AtMost(value),
                4 => Test::Greater(value),
                _ => Test::AtLeast(value),
            };
            test.matches(Value::Int(a.into())).into()
        }
        6..=9 if a <= 2 && b <= 2 => match op {
            6 if a == 0 || b == 0 => 0,
            6 if a == 1 && b == 1 => 1,
            7 if a == 1 || b == 1 => 1,
            7 if a == 0 && b == 0 => 0,
            8 if a != 2 => 1 - a,
            9 if a == 0 && b != 2 => 3,
            9 if a == 1 => b,
            _ => 2,
        },
        _ => 255,
    }
}

#[cfg(test)]
mod browser {
    use super::bm_decide;

    #[test]
    fn comparison_and_missing_evidence() {
        assert_eq!(bm_decide(2, 1, 2), 1);
        assert_eq!(bm_decide(2, 2, 2), 0);
        assert_eq!(bm_decide(6, 0, 2), 0);
        assert_eq!(bm_decide(7, 1, 2), 1);
        assert_eq!(bm_decide(8, 2, 0), 2);
        assert_eq!(bm_decide(9, 0, 2), 2);
        assert_eq!(bm_decide(9, 1, 0), 0);
        assert_eq!(bm_decide(9, 0, 1), 3);
        assert_eq!(bm_decide(0, 5, 5), 255);
    }
}

/// Browser and native FFI for signed effects, probabilities, exact counts and
/// interned nominal categories. Missingness is explicit, never encoded as NaN.
#[no_mangle]
pub extern "C" fn bm_compare(kind: u32, op: u32, a: f64, b: f64) -> u32 {
    let convert = |x: f64| match kind {
        0 if x.is_finite() => Some(Value::Real(x)),
        1 if (0.0..=1.0).contains(&x) => Some(Value::Frequency(x)),
        2 | 3 if (0.0..=9007199254740991.0).contains(&x) && x.fract() == 0.0 => {
            Some(Value::Int(x as u64))
        }
        _ => None,
    };
    if kind == 4 && op <= 5 {
        return 2;
    }
    let (Some(actual), Some(target)) = (convert(a), convert(b)) else {
        return 255;
    };
    if kind == 3 && op > 1 {
        return 255;
    }
    let test = match op {
        0 => Test::Equal(target),
        1 => Test::NotEqual(target),
        2 => Test::Less(target),
        3 => Test::AtMost(target),
        4 => Test::Greater(target),
        5 => Test::AtLeast(target),
        _ => return 255,
    };
    test.matches(actual).into()
}

#[test]
fn typed_browser_decisions() {
    assert_eq!(bm_compare(0, 2, -1.25, -1.0), 1);
    assert_eq!(bm_compare(1, 2, 0.05, 0.05), 0);
    assert_eq!(bm_compare(1, 2, -0.1, 0.05), 255);
    assert_eq!(bm_compare(0, 0, f64::NAN, 0.0), 255);
    assert_eq!(bm_compare(2, 0, 6.2, 6.2), 255);
    assert_eq!(bm_compare(3, 1, 4.0, 6.0), 1);
    assert_eq!(bm_compare(3, 4, 4.0, 6.0), 255);
    assert_eq!(bm_compare(4, 0, 0.0, 0.0), 2);
}

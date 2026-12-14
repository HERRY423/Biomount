//! Stateful conjunctions over prevalidated scalar observations, with sparse invalidation.

pub mod index;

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

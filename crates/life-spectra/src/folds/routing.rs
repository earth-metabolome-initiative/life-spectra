//! Stable routing of new components around existing folds.

use core::cmp::Reverse;
use std::collections::BTreeMap;

use super::{
    Fold, IdentityRow, NearEdge, PairRow, Structure, Threshold,
    cluster::{Component, Components},
};

/// Published folds touching a new vertex or component.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Anchor {
    /// No assigned fold touches the component.
    Free,
    /// Exactly one fold touches the component.
    Single(Fold),
    /// Multiple folds touch the component.
    Conflict,
}

impl Anchor {
    /// Adds a published neighbor unless that neighbor is excluded.
    fn include(&mut self, fold: Fold) {
        if fold != Fold::None {
            self.merge(Self::Single(fold));
        }
    }

    /// Combines the published evidence from two portions of a component.
    fn merge(&mut self, other: Self) {
        *self = match (*self, other) {
            (Self::Free, anchor) | (anchor, Self::Free) => anchor,
            (Self::Single(first), Self::Single(second)) if first == second => Self::Single(first),
            _ => Self::Conflict,
        };
    }
}

/// Counts structures assigned to the three participating folds.
#[derive(Default)]
struct Counts {
    /// Current training count.
    training: usize,
    /// Current validation count.
    validation: usize,
    /// Current test count.
    test: usize,
}

impl Counts {
    /// Adds all members of an assigned group.
    const fn add(&mut self, fold: Fold, size: usize) {
        match fold {
            Fold::Training => self.training += size,
            Fold::Validation => self.validation += size,
            Fold::Test => self.test += size,
            Fold::None => {}
        }
    }

    /// Selects the largest deficit against the final target shares.
    fn most_underfilled(&self, population: usize) -> Fold {
        let maximum = self.training.max(self.validation).max(self.test);
        let score = |share, count| share * population + 10 * (maximum - count);
        let training = score(8_usize, self.training);
        let validation = score(1, self.validation);
        let test = score(1, self.test);
        if training >= validation.max(test) {
            Fold::Training
        } else if validation >= test {
            Fold::Validation
        } else {
            Fold::Test
        }
    }
}

/// Assigns whole new components without crossing a published fold boundary.
pub(super) fn assign_folds<'input>(
    structures: &[Structure<'input>],
    edges: &[NearEdge],
) -> BTreeMap<&'input str, Fold> {
    let mut folds: Vec<_> = structures.iter().map(|structure| structure.published_fold).collect();
    let mut anchors = vec![Anchor::Free; structures.len()];
    for edge in edges {
        match (folds[edge.first], folds[edge.second]) {
            (Some(fold), None) => anchors[edge.second].include(fold),
            (None, Some(fold)) => anchors[edge.first].include(fold),
            _ => {}
        }
    }
    for (fold, anchor) in folds.iter_mut().zip(&anchors) {
        if *anchor == Anchor::Conflict {
            *fold = Some(Fold::None);
        }
    }
    let mut groups = Components::new(structures.len());
    for edge in edges {
        if folds[edge.first].is_none() && folds[edge.second].is_none() {
            groups.join(edge.first, edge.second);
        }
    }
    route_components(&mut folds, &anchors, groups.members());
    structures
        .iter()
        .zip(folds)
        .map(|(structure, fold)| (structure.planar_key, fold.unwrap_or(Fold::None)))
        .collect()
}

/// Inherits single anchors and balances the remaining whole components.
fn route_components(folds: &mut [Option<Fold>], anchors: &[Anchor], components: Vec<Component>) {
    let mut counts = Counts::default();
    for &fold in folds.iter().flatten() {
        counts.add(fold, 1);
    }
    let mut pending = Vec::new();
    for component in components {
        if folds[component.first].is_some() {
            continue;
        }
        let mut anchor = Anchor::Free;
        for member in component.members() {
            anchor.merge(anchors[member]);
        }
        let fold = match anchor {
            Anchor::Free => {
                pending.push(component);
                continue;
            }
            Anchor::Single(fold) => fold,
            Anchor::Conflict => Fold::None,
        };
        apply_fold(folds, &component, fold, &mut counts);
    }
    let population = counts.training
        + counts.validation
        + counts.test
        + pending.iter().map(Component::len).sum::<usize>();
    pending.sort_unstable_by_key(|component| (Reverse(component.len()), component.first));
    for (queue_index, component) in pending.into_iter().enumerate() {
        let fold =
            if queue_index == 0 { Fold::Training } else { counts.most_underfilled(population) };
        apply_fold(folds, &component, fold, &mut counts);
    }
}

/// Assigns a whole component and updates the participating fold totals.
fn apply_fold(folds: &mut [Option<Fold>], component: &Component, fold: Fold, counts: &mut Counts) {
    for member in component.members() {
        folds[member] = Some(fold);
    }
    counts.add(fold, component.len());
}

/// Derives each held-out grade from its least separated training pair.
pub(super) fn grade<'input>(
    folds: &BTreeMap<&'input str, Fold>,
    pairs: &[PairRow<'input>],
    identities: &[IdentityRow<'input>],
) -> BTreeMap<&'input str, Option<Threshold>> {
    let mut grades: BTreeMap<_, _> = folds
        .iter()
        .filter(|(_, fold)| matches!(fold, Fold::Validation | Fold::Test))
        .map(|(&key, _)| (key, Some(Threshold::Fifteen)))
        .collect();
    for pair in pairs.iter().filter(|pair| pair.lower_bound < Threshold::Fifteen.edits()) {
        let proved = [Threshold::Ten, Threshold::Five]
            .into_iter()
            .find(|threshold| pair.lower_bound >= threshold.edits());
        restrict_grade(folds, &mut grades, pair.first, pair.second, proved);
    }
    for identity in identities {
        restrict_grade(folds, &mut grades, identity.first, identity.second, None);
    }
    grades
}

/// Applies a pair's limit only if it connects training to a held-out fold.
fn restrict_grade(
    folds: &BTreeMap<&str, Fold>,
    grades: &mut BTreeMap<&str, Option<Threshold>>,
    first: &str,
    second: &str,
    proved: Option<Threshold>,
) {
    let held_out = if folds.get(first) == Some(&Fold::Training) {
        second
    } else if folds.get(second) == Some(&Fold::Training) {
        first
    } else {
        return;
    };
    if let Some(grade) = grades.get_mut(held_out) {
        *grade = (*grade).min(proved);
    }
}

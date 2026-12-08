//! Connected components of the near graph.

use std::collections::{BTreeMap, btree_map::Entry};

/// A nonempty near component with members in increasing index order.
pub(super) struct Component {
    /// Smallest member index.
    pub(super) first: usize,
    /// The remaining members in increasing order.
    rest: Vec<usize>,
}

impl Component {
    /// Iterates the component in planar key order.
    pub(super) fn members(&self) -> impl Iterator<Item = usize> + '_ {
        core::iter::once(self.first).chain(self.rest.iter().copied())
    }

    /// Counts all members of the component.
    pub(super) const fn len(&self) -> usize {
        1 + self.rest.len()
    }
}

/// Disjoint sets with path shortening and union by component size.
pub(super) struct Components {
    /// Parent of each graph index.
    parents: Vec<usize>,
    /// Size of each root's component.
    sizes: Vec<usize>,
}

impl Components {
    /// Creates one single-member component per structure.
    pub(super) fn new(size: usize) -> Self {
        Self { parents: (0..size).collect(), sizes: vec![1; size] }
    }

    /// Returns the root and shortens the queried path.
    fn root(&mut self, mut member: usize) -> usize {
        while self.parents[member] != member {
            self.parents[member] = self.parents[self.parents[member]];
            member = self.parents[member];
        }
        member
    }

    /// Merges the components joined by a near edge.
    pub(super) fn join(&mut self, first: usize, second: usize) {
        let mut first = self.root(first);
        let mut second = self.root(second);
        if first == second {
            return;
        }
        if self.sizes[first] < self.sizes[second] {
            core::mem::swap(&mut first, &mut second);
        }
        self.parents[second] = first;
        self.sizes[first] += self.sizes[second];
    }

    /// Groups members in increasing order and orders groups by their first
    /// member.
    pub(super) fn members(mut self) -> Vec<Component> {
        let mut groups = BTreeMap::<usize, Component>::new();
        for index in 0..self.parents.len() {
            match groups.entry(self.root(index)) {
                Entry::Occupied(mut group) => group.get_mut().rest.push(index),
                Entry::Vacant(group) => {
                    group.insert(Component { first: index, rest: Vec::new() });
                }
            }
        }
        let mut members: Vec<_> = groups.into_values().collect();
        members.sort_unstable_by_key(|component| component.first);
        members
    }
}

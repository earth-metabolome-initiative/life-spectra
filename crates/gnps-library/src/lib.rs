#![doc = include_str!("../README.md")]

mod catalogue;
mod client;
mod download;
mod error;

pub use catalogue::{Catalogue, ChangeSet, Library, LibraryKind};
pub use client::{Client, GNPS_BASE_URL, Limits};
pub use download::Download;
pub use error::Error;

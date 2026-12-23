//! tdrs-core: pure-logic port of TD2 v1.1.0 (translator.py + LongOrfs.py helpers).
//! Pure logic only: no I/O and no global parallel state.
pub mod longorfs;
pub mod tables;
pub mod top;
pub mod translator;

pub use longorfs::*;
pub use tables::{get_table, legal_tables, ncbi_table_name, stopless_tables};
pub use translator::{
    one_to_three_letter, standardize_sequence, Orf, OrfType, Td2Error, Translation, Translator,
};

// SPDX-License-Identifier: LGPL-3.0-or-later
//! GFN2-xTB and GFN-FF for a web page: a few plain functions around axtb. Lengths are in bohr and
//! energies in Eh. What fails returns null, NaN or 1, and `message` says why.

use axtb_base::method::{Method, Want};
use std::cell::RefCell;
use std::slice::{from_raw_parts, from_raw_parts_mut};

pub struct Work {
    method: Box<dyn Method>,
    gradient: Vec<f64>,
}

thread_local!(static MESSAGE: RefCell<String> = const { RefCell::new(String::new()) });

fn fail<T>(text: impl ToString, value: T) -> T {
    MESSAGE.with(|m| *m.borrow_mut() = text.to_string());
    value
}

#[no_mangle]
pub extern "C" fn message() -> *const u8 {
    MESSAGE.with(|m| m.borrow().as_ptr())
}
#[no_mangle]
pub extern "C" fn message_length() -> usize {
    MESSAGE.with(|m| m.borrow().len())
}

/// Memory for arguments, on a multiple of 8
#[no_mangle]
pub extern "C" fn take(bytes: usize) -> *mut u64 {
    Box::leak(vec![0u64; bytes.div_ceil(8)].into_boxed_slice()).as_mut_ptr()
}
/// # Safety
/// `at` and `bytes` must be those of one call of `take`.
#[no_mangle]
pub unsafe extern "C" fn give(at: *mut u64, bytes: usize) {
    drop(Box::from_raw(std::ptr::slice_from_raw_parts_mut(at, bytes.div_ceil(8))));
}

/// Start with GFN2-xTB (`kind` 2), in a solvent if its name is not empty, or with GFN-FF (`kind` 0),
/// whose bonds are those at the positions `at` of `n` atoms with the numbers `z`.
///
/// # Safety
/// The pointers must be to as many numbers as that takes.
#[no_mangle]
pub unsafe extern "C" fn open(kind: i32, n: usize, z: *const u32, at: *const f64, charge: i32, unpaired: usize, solvent: *const u8, length: usize) -> *mut Work {
    let numbers: Vec<usize> = from_raw_parts(z, n).iter().map(|&z| z as usize).collect();
    let positions = from_raw_parts(at as *const [f64; 3], n);
    let solvent = String::from_utf8_lossy(from_raw_parts(solvent, length)).into_owned();
    let method = if kind == 2 {
        let mut options = axtb::Options { threads: 1, conventions: axtb::Conventions::Xtb, ..Default::default() };
        if !solvent.is_empty() {
            options.solvation = Some(axtb::SolvationSpec { model: axtb::SolvationModel::Alpb, solvent, state: Default::default() });
        }
        axtb::Calculator::new(axtb::Hamiltonian::Gfn2, &numbers, positions, charge as _, Some(unpaired), options)
            .map(|c| Box::new(c) as Box<dyn Method>)
            .map_err(|e| e.to_string())
    } else {
        let options = axtb_gfnff::Options { threads: 1, conventions: axtb_gfnff::Conventions::Xtb680, ..Default::default() };
        axtb_gfnff::Calculator::new(&numbers, positions, charge as _, options).map(|c| Box::new(c) as Box<dyn Method>).map_err(|e| e.to_string())
    };
    match method {
        Ok(method) => Box::into_raw(Box::new(Work { method, gradient: vec![0.0; 3 * n] })),
        Err(e) => fail(e, std::ptr::null_mut()),
    }
}
/// # Safety
/// `work` must come from `open`, and is gone afterwards.
#[no_mangle]
pub unsafe extern "C" fn close(work: *mut Work) {
    drop(Box::from_raw(work));
}

/// The energy at some positions; the gradient is then at `gradient`
///
/// # Safety
/// `work` must come from `open`, for `n` atoms.
#[no_mangle]
pub unsafe extern "C" fn energy(work: *mut Work, n: usize, at: *const f64) -> f64 {
    let work = &mut *work;
    match work.method.singlepoint(from_raw_parts(at as *const [f64; 3], n), &Want { gradient: true, ..Default::default() }) {
        Ok(found) => {
            work.gradient.copy_from_slice(found.gradient.unwrap_or_default().as_flattened());
            found.energy
        }
        Err(e) => fail(e, f64::NAN),
    }
}
/// # Safety
/// `work` must come from `open`.
#[no_mangle]
pub unsafe extern "C" fn gradient(work: *const Work) -> *const f64 {
    (*work).gradient.as_ptr()
}

/// The second derivatives of the energy, 3n × 3n numbers, into `to`
///
/// # Safety
/// `work` must come from `open`, for `n` atoms, and `to` have that much space.
#[no_mangle]
pub unsafe extern "C" fn hessian(work: *mut Work, n: usize, at: *const f64, to: *mut f64) -> i32 {
    match (*work).method.hessian(from_raw_parts(at as *const [f64; 3], n), &Default::default()) {
        Ok(found) => {
            from_raw_parts_mut(to, 9 * n * n).copy_from_slice(&found.hessian);
            0
        }
        Err(e) => fail(e, 1),
    }
}

/// The Wiberg bond orders of GFN2-xTB, n × n numbers, into `to`
///
/// # Safety
/// As for `hessian`.
#[no_mangle]
pub unsafe extern "C" fn bond_orders(work: *mut Work, n: usize, at: *const f64, to: *mut f64) -> i32 {
    match (*work).method.singlepoint(from_raw_parts(at as *const [f64; 3], n), &Want { bond_orders: true, ..Default::default() }) {
        Ok(found) => match found.electronic.and_then(|e| e.bond_orders) {
            Some(orders) => {
                from_raw_parts_mut(to, n * n).copy_from_slice(&orders);
                0
            }
            None => fail("This method has no bond orders", 1),
        },
        Err(e) => fail(e, 1),
    }
}

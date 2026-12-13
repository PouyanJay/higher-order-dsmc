//! The tests of the article as a WebAssembly kernel.
//!
//! Built for `wasm32-unknown-unknown`, this crate is the file that the
//! article loads to run its tests in the reader's browser. It adds nothing
//! to the tests: it hands a request to [`hdsmc_tests::run_json`] and the
//! answer back, across the border between the page and the kernel.
//!
//! Only numbers cross that border, so text is passed as bytes in the
//! memory of the kernel:
//!
//! 1. The page asks for room with [`hdsmc_alloc`], writes its request
//!    there as UTF-8, and calls [`hdsmc_run`] with the place and the
//!    length.
//! 2. The kernel answers with the place of its answer: four bytes that
//!    give the length of the text, lowest first, and then the text.
//! 3. The page reads the answer and gives both rooms back with
//!    [`hdsmc_free`], the answer with its four bytes counted in.
//!
//! [`hdsmc_describe`] answers in the same way and needs no request. The
//! TypeScript in `web/` does all of this, and is the only caller.
//!
//! The functions are the same on a laptop, where the tests of this crate
//! call them.

/// The bytes that give the length of an answer, ahead of its text.
pub const LENGTH_BYTES: usize = 4;

/// Room for `len` bytes, to be given back with [`hdsmc_free`].
#[unsafe(no_mangle)]
pub extern "C" fn hdsmc_alloc(len: usize) -> *mut u8 {
    Box::into_raw(vec![0_u8; len].into_boxed_slice()).cast()
}

/// Gives back room that [`hdsmc_alloc`], [`hdsmc_run`] or
/// [`hdsmc_describe`] handed out.
///
/// # Safety
///
/// `ptr` and `len` must be a place that one of those three handed out and
/// its full length, an answer with its four bytes of length counted in,
/// and the room must not have been given back before.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn hdsmc_free(ptr: *mut u8, len: usize) {
    // SAFETY: by the contract above this is a boxed slice of `len` bytes
    // that this crate made and still owns.
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)) });
}

/// Runs the test that the request asks for.
///
/// The request is `len` bytes of JSON at `ptr`, and stays the caller's.
/// The answer is JSON too, `{"ok": result}` or `{"error": "why not"}`,
/// behind its length, and is the caller's to give back.
///
/// # Safety
///
/// `ptr` must be the place of `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn hdsmc_run(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: by the contract above.
    let request = unsafe { std::slice::from_raw_parts(ptr, len) };
    let answer = match std::str::from_utf8(request) {
        Ok(request) => hdsmc_tests::run_json(request),
        Err(_) => r#"{"error":"the request is not text"}"#.to_string(),
    };
    hand_over(&answer)
}

/// The version of the code and the tests that can be run, as JSON behind
/// its length. The answer is the caller's to give back.
#[unsafe(no_mangle)]
pub extern "C" fn hdsmc_describe() -> *mut u8 {
    hand_over(&hdsmc_tests::describe_json())
}

/// A text behind its length, in room that the caller is to give back.
fn hand_over(text: &str) -> *mut u8 {
    let length = u32::try_from(text.len()).expect("an answer is shorter than 4 GB");
    let mut bytes = Vec::with_capacity(LENGTH_BYTES + text.len());
    bytes.extend_from_slice(&length.to_le_bytes());
    bytes.extend_from_slice(text.as_bytes());
    Box::into_raw(bytes.into_boxed_slice()).cast()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reads an answer as the page does, and gives its room back.
    fn read(answer: *mut u8) -> String {
        // SAFETY: an answer is four bytes of length and then that many
        // bytes of text.
        unsafe {
            let mut length = [0; LENGTH_BYTES];
            length.copy_from_slice(std::slice::from_raw_parts(answer, LENGTH_BYTES));
            let length = u32::from_le_bytes(length) as usize;
            let text = std::slice::from_raw_parts(answer.add(LENGTH_BYTES), length).to_vec();
            hdsmc_free(answer, LENGTH_BYTES + length);
            String::from_utf8(text).expect("an answer is text")
        }
    }

    /// Asks as the page does.
    fn ask(request: &[u8]) -> String {
        let room = hdsmc_alloc(request.len());
        // SAFETY: the room is as long as the request, and is given back
        // once.
        unsafe {
            std::ptr::copy_nonoverlapping(request.as_ptr(), room, request.len());
            let answer = hdsmc_run(room, request.len());
            hdsmc_free(room, request.len());
            read(answer)
        }
    }

    #[test]
    fn a_request_is_answered_as_the_tests_answer_it() {
        let request = r#"{"test":14,"particles":2000,"runs":2}"#;
        let answer = ask(request.as_bytes());
        assert!(answer.starts_with(r#"{"ok":{"test":14,"#), "{answer}");
        assert_eq!(answer, hdsmc_tests::run_json(request));
    }

    #[test]
    fn what_cannot_be_run_is_answered_with_the_reason() {
        assert_eq!(
            ask(br#"{"test":20}"#),
            r#"{"error":"there is no test 20 to run: the tests are [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]"}"#
        );
        assert!(ask(b"").starts_with(r#"{"error":"the request cannot be read"#));
        assert!(ask(b"{").starts_with(r#"{"error":"the request cannot be read"#));
        assert_eq!(ask(&[0xff, 0xfe]), r#"{"error":"the request is not text"}"#);
    }

    #[test]
    fn the_tests_are_described() {
        let described = read(hdsmc_describe());
        assert_eq!(described, hdsmc_tests::describe_json());
        assert!(described.contains(r#""title":"One map of the error""#));
    }
}

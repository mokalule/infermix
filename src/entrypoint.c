/* Ensure the linker retains the Rust static library.
 *
 * The R init routine lives inside libinfermix.a. Without a C translation unit
 * referencing it, the linker can drop the archive entirely and R then fails to
 * find the registered routines at load time. */
void R_init_infermix_extendr(void *dll);

void R_init_infermix(void *dll) {
    R_init_infermix_extendr(dll);
}

/* Silences a macOS "has no symbols" warning for an otherwise empty object. */
void infermix_placeholder(void) {}

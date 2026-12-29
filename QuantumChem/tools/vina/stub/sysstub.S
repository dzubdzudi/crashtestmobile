/* Lilian — point d'entrée de contournement du filtre seccomp d'Android (aarch64).
 *
 * Android interdit à ses applications certains appels système que la glibc statique emploie dès son démarrage
 * (set_robust_list, rseq, clone3, statx, faccessat2, mbind…). Le noyau répond en envoyant SIGSYS au processus, qui
 * meurt (code 159). Ce point d'entrée installe, AVANT le moindre appel de la glibc, un gestionnaire de SIGSYS qui
 * ne fait qu'écrire -ENOSYS dans x0 du contexte interrompu : l'appel interdit « échoue proprement » et la glibc
 * retombe sur ses chemins de repli (clone au lieu de clone3, fstatat au lieu de statx, etc.).
 *
 * Premier mot de la fonction : « sub sp, sp, #0x30 » = 0xD100C3FF (c'est la signature que l'écran Info cherche).
 * Rien n'est modifié que x0-x3, x8-x9 ; sp et x0 d'origine sont rétablis avant de sauter à _start.
 */
    .text
    .align 4
    .global sysstub_entry
    .type   sysstub_entry, %function
sysstub_entry:
    sub     sp, sp, #0x30
    mov     x9, x0
    adrp    x1, sysstub_handler
    add     x1, x1, :lo12:sysstub_handler
    mov     x2, #4                  /* SA_SIGINFO */
    stp     x1, x2, [sp]            /* sa_handler, sa_flags */
    stp     xzr, xzr, [sp, #16]     /* masque vide (et sa_restorer éventuel) */
    mov     x0, #31                 /* SIGSYS */
    mov     x1, sp
    mov     x2, #0
    mov     x3, #8                  /* taille du sigset du noyau */
    mov     x8, #134                /* rt_sigaction */
    svc     #0
    mov     x0, x9
    add     sp, sp, #0x30
    b       _start
    .size   sysstub_entry, .-sysstub_entry

    .align 4
    .type   sysstub_handler, %function
sysstub_handler:
    mov     x3, #-38                /* -ENOSYS */
    str     x3, [x2, #184]          /* ucontext->uc_mcontext.regs[0] */
    ret
    .size   sysstub_handler, .-sysstub_handler
    .section .note.GNU-stack,"",%progbits

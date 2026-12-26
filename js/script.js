// The header and nav are written into each page's HTML (so they show up
// immediately); this script adds the shared footer and the scroll behavior.
// To add a page, copy the <header> block from an existing page and move
// class="active" aria-current="page" onto the new page's link.

document.addEventListener('DOMContentLoaded', function() {
    document.body.insertAdjacentHTML('beforeend', createFooter());
    openWithTaps(document.querySelector('footer p:last-child'));

    // Slim the sticky header down once the page has scrolled
    const header = document.getElementById('main-header');
    const update = () => header.classList.toggle('scrolled', window.scrollY > 10);
    window.addEventListener('scroll', update, { passive: true });
    update();
});

// An app that nothing links to yet: typing DFT, in capitals, on any page opens it, and so do
// five quick taps on the last line of the footer, for phones
const openApp = () => {
    if (!location.pathname.startsWith('/apps/scf/')) location.href = '/apps/scf/';
};

const SECRET = 'DFT';
let typed = '';
document.addEventListener('keydown', event => {
    const writing = event.target.closest?.('input, textarea, select, [contenteditable]');
    if (event.key === 'Shift' || event.repeat || writing) return;
    const letter = !event.ctrlKey && !event.metaKey && !event.altKey && event.key.length === 1;
    typed = letter ? (typed + event.key).slice(-SECRET.length) : '';
    if (typed === SECRET) openApp();
});

function openWithTaps(line) {
    let taps = 0;
    let last = -Infinity;
    // No zoom, selection or flash
    line.style.cssText = 'touch-action: manipulation; -webkit-user-select: none; user-select: none; -webkit-tap-highlight-color: transparent';
    line.addEventListener('click', event => {
        taps = event.timeStamp - last < 600 ? taps + 1 : 1;
        last = event.timeStamp;
        if (taps === 5) openApp();
    });
}

function createFooter() {
    const year = new Date().getFullYear();
    return `
        <footer>
            <p>Evangelista Lab · Department of Chemistry, Emory University<br>
                1515 Dickey Dr. NE, Atlanta, GA 30322</p>
            <p>© ${year} Evangelista Lab</p>
        </footer>
    `;
}

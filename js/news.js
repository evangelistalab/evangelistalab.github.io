// Home page news: renders the items in news-data.js into #news. Shows the
// most recent few and a button that reveals the rest. If there is no news,
// the section stays hidden.

import { NEWS } from './news-data.js';

const SHOWN = 5;            // items visible before "Show all"
const MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun',
                'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];

const section = document.getElementById('news');
const list = section.querySelector('.news-list');

// "2026-12-12" -> "Dec 12, 2026"; "2026-12" -> "Dec 2026"
function formatDate(date) {
    const [year, month, day] = date.split('-').map(Number);
    const name = MONTHS[month - 1];
    return day ? `${name} ${day}, ${year}` : `${name} ${year}`;
}

function render() {
    const items = [...NEWS].sort((a, b) => b.date.localeCompare(a.date));
    if (items.length === 0) return;

    items.forEach((item, i) => {
        const li = document.createElement('li');
        if (i >= SHOWN) li.hidden = true;
        const time = document.createElement('time');
        time.dateTime = item.date;
        time.textContent = formatDate(item.date);
        const text = document.createElement('span');
        text.className = 'news-text';
        text.innerHTML = item.text;
        li.append(time, text);
        list.append(li);
    });

    if (items.length > SHOWN) {
        const button = document.createElement('button');
        button.type = 'button';
        button.className = 'news-more';
        const label = (expanded) =>
            expanded ? 'Show recent news' : `Show all news (${items.length})`;
        button.textContent = label(false);
        button.setAttribute('aria-expanded', 'false');
        button.addEventListener('click', () => {
            const expanded = button.getAttribute('aria-expanded') !== 'true';
            list.querySelectorAll('li').forEach((li, i) => {
                if (i >= SHOWN) li.hidden = !expanded;
            });
            button.setAttribute('aria-expanded', String(expanded));
            button.textContent = label(expanded);
        });
        section.append(button);
    }

    section.hidden = false;
}

render();

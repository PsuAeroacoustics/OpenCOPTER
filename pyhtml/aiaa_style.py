"""AIAA reference style for the manual: numbered in the order cited, e.g.

[1] Hess, J. L., and Smith, A. M. O., "Calculation of Potential Flow About
    Arbitrary Bodies," Progress in Aerospace Sciences, Vol. 8, 1967, pp. 1-138.
    https://doi.org/10.1016/0376-0421(67)90003-6

Titles are printed as they are in biblio.bib, so write them there with the
capitals they should have.
"""
from pybtex.plugin import register_plugin
from pybtex.style.formatting import BaseStyle
from pybtex.style.names import BaseNameStyle, name_part
from pybtex.style.template import (
    field, first_of, href, join, names, optional, sentence, tag, words
)

authors = names('author', sep=', ', sep2=', and ', last_sep=', and ')
year = field('year')
number = join[optional['No. ', field('number')]]
title = join['“', field('title'), ',”']
link = first_of[
    optional[href[join['https://doi.org/', field('doi', raw=True)],
                  join['https://doi.org/', field('doi', raw=True)]]],
    optional[href[field('url', raw=True), field('url', raw=True)]],
    '',
]


def pages(name='pages'):
    return join['pp. ', field(name, apply_func=_dashify)]


def _dashify(text):
    return '–'.join(part.strip() for part in str(text).replace('–', '-').split('-') if part)


class AIAANameStyle(BaseNameStyle):
    """van der Wall, B. G.; McCloud, J. L., III"""

    def format(self, person, abbr=True):
        return join[
            name_part(tie=True)[person.rich_prelast_names],
            name_part[person.rich_last_names],
            name_part(before=', ', abbr=abbr)[person.rich_first_names + person.rich_middle_names],
            name_part(before=', ')[person.rich_lineage_names],
        ]


class AIAAStyle(BaseStyle):
    default_name_style = 'aiaa'
    default_label_style = 'number'
    default_sorting_style = 'none'

    def __init__(self, *args, **kwargs):
        kwargs['abbreviate_names'] = True
        super().__init__(*args, **kwargs)

    def _entry(self, *middle):
        """Authors, title, the entry's own part, and its link."""
        return words[join[authors, ', ', title], sentence(sep=', ')[middle], link]

    def get_article_template(self, e):
        return self._entry(
            tag('em')[field('journal')],
            optional[join['Vol. ', field('volume')]],
            optional[join['No. ', field('number')]],
            year,
            optional[pages()],
        )

    def get_inproceedings_template(self, e):
        # An AIAA paper is given by its number, other papers by their meeting.
        if 'number' in e.fields:
            return self._entry(field('number'), join[optional[field('month'), ' '], year])
        return self._entry(
            tag('em')[field('booktitle')],
            optional[field('publisher')],
            optional[field('address')],
            join[optional[field('month'), ' '], year],
            optional[field('note')],
            optional[pages()],
        )

    def get_incollection_template(self, e):
        return self._entry(
            tag('em')[field('booktitle')],
            optional[join['edited by ', field('editedby')]],
            optional[join['Vol. ', field('volume')]],
            optional[field('series')],
            field('publisher'),
            field('address'),
            year,
            optional[pages()],
        )

    def get_techreport_template(self, e):
        return self._entry(field('number'), join[optional[field('month'), ' '], year])

    def get_phdthesis_template(self, e):
        return self._entry('Ph.D. Dissertation', optional[field('department')],
                           field('school'), field('address'), year)

    def get_misc_template(self, e):
        return self._entry(field('howpublished'), year)

    def get_book_template(self, e):
        return words[
            join[authors, ', ', tag('em')[field('title')]],
            sentence(sep=', ')[optional[join[field('edition'), ' ed.']], field('publisher'),
                               field('address'), year, optional[field('note')]],
            link,
        ]


register_plugin('pybtex.style.names', 'aiaa', AIAANameStyle)
register_plugin('pybtex.style.formatting', 'aiaa', AIAAStyle)

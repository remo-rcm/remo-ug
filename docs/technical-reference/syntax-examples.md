# Examples

Legacy examples of Sphinx and Bootstrap styling are retained here for reference. For new pages, use the [Markdown examples](markdown-examples.md).

## Headings

This is a first level heading (`h1`).

### Sub-Heading

This is a second level heading (`h2`).

#### Sub-Sub-Heading

This is a third level heading (`h3`).

## Code

The Sphinx Bootstrap Theme uses Bootstrap styling for `inline code text` and :

    multiline
    code text

Here's an included example with line numbers.

<div class="literalinclude" linenos="">

../../sphinx_bootstrap_theme/\_\_init\_\_.py

</div>

It also works with existing Sphinx highlighting:

``` html
<html>
  <body>Hello World</body>
</html>
```

``` python
def hello():
    """Greet."""
    return "Hello World"
```

``` javascript
/**
 * Greet.
 */
function hello(): {
  return "Hello World";
}
```

## Admonitions

The Sphinx Bootstrap Theme uses the Bootstrap `alert` classes for Sphinx admonitions.

### Note

> [!NOTE]
> This is a **note**.

### Todo

<div class="todo">

This is a **todo**.

</div>

### Warning

> [!WARNING]
> This is a **warning**.

### Danger

<div class="danger">

<div class="title">

Danger

</div>

This is **danger**-ous.

</div>

## Footnotes

I have footnoted a first item[^1] and second item[^2]. This also references the second item[^3].

**Footnotes**

## Icons

Icons are different in Bootstrap 2 and 3, so you will only see an icon below for the version of Bootstrap that we used to build these docs.

### Bootstrap 2

The following template HTML:

``` html
<span class="icon-star-empty"></span>
```

translates to a neat star:

<span class="icon-star-empty"></span>

### Bootstrap 3

The following template HTML:

``` html
<span class="glyphicon glyphicon-star-empty"></span>
```

translates to a neat star:

<span class="glyphicon glyphicon-star-empty"></span>

## Tables

Here are some examples of Sphinx [tables](http://sphinx-doc.org/rest.html#rst-tables). The Sphinx Bootstrap Theme removes all Sphinx `docutils` classes and replaces them with the default Bootstrap `table` class. You can add additional table classes using the Sphinx `cssclass::` directive, as demonstrated in the following tables.

### Grid

A "\*\*bordered\*\*" grid table:

<div class="cssclass">

table-bordered

</div>

| Header1     | Header2 | Header3 | Header4 |
|-------------|---------|---------|---------|
| row1, cell1 | cell2   | cell3   | cell4   |
| row2 ...    | ...     | ...     |         |
| ...         | ...     | ...     |         |

which uses the directive:

    .. cssclass:: table-bordered

### Simple

A simple "\*\*striped\*\*" table:

<div class="cssclass">

table-striped

</div>

| H1    | H2    | H3    |
|-------|-------|-------|
| cell1 | cell2 | cell3 |
| ...   | ...   | ...   |
| ...   | ...   | ...   |

which uses the directive:

    .. cssclass:: table-striped

And a "\*\*hoverable\*\*" table:

<div class="cssclass">

table-hover

</div>

| H1    | H2    | H3    |
|-------|-------|-------|
| cell1 | cell2 | cell3 |
| ...   | ...   | ...   |
| ...   | ...   | ...   |

which uses the directive:

    .. cssclass:: table-hover

## Code Documentation

An example Python function.

> Format the exception with a traceback.
>
> param etype  
> exception type
>
> param value  
> exception value
>
> param tb  
> traceback object
>
> param limit  
> maximum number of stack frames to show
>
> type limit  
> integer or None
>
> rtype  
> list of strings

An example JavaScript function.

> param string name  
> The name of the animal
>
> param number age  
> an optional age for the animal

[^1]: My first footnote.

[^2]: My second footnote.

[^3]: My second footnote.

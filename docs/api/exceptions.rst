Exceptions
==========

.. py:module:: localcider

If you're into exception handling, localCIDER has a set of defined exceptions (all of which inherit from the ``Exception`` base class). These can be accessed by importing ``localcider``, e.g. ``localcider.SequenceException``.

.. autoexception:: SequenceException
.. autoexception:: SequenceFileParserException
.. autoexception:: SequenceComplexityException
.. autoexception:: PlottingException
.. autoexception:: ResTableException

The exceptions below are only used by the Wang-Landau code, which is still being developed.

.. autoexception:: KeyFileException
.. autoexception:: WLException
